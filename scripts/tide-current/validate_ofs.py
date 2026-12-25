#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Gauge check of the NOAA OFS chart-datum water level (#55).

The coastal OFS regulargrid files carry `zetatomllw`, NOAA's own water level
above Mean Lower Low Water. In the Great Lakes models `zetatomllw` equals
`zeta`, and `zeta` is the level above each lake's Low Water Datum (LWD).
Before a region publishes such a field as `_wl_mllw` / `_wl_lwd`
(`datum_method: provider_field`), this script compares it with CO-OPS gauges
on the same datum, with the gate of validate_datum.py (#28 E, one-sided:
too much water fails). No separation grid: the field itself is checked.

Model water level: every cycle of the window, leads +1..+6 h (+3/+6 h for
the 3-hourly models; a model with one cycle a day: every lead up to +24 h),
read from the public NOAA S3 bucket (noaa-nos-ofs-pds) by range requests.
The value at a gauge is that of the cell the published file would have:
the generator's block pooling (generate_ofs_gribs.process_model: target
resolution, wet test on currents, zeta and depth > WL_MIN_DEPTH_M) on the
native cells of the block. The block is the nearest one within
max(MAX_KM, MAX_CELLS pooled cells) that has a value at
>= MIN_VALID_FRACTION of the steps.

Per gauge and per region: scoring, gate and accept_low as in
validate_datum.py, with the lower bound -OFFICIAL_MIN_M (the field is the
provider's own chart-datum level, so there is no MSL-LAT surface).

The report records what a pass holds for (catalog `datum_validated`, #55):
  - the model version of the files read (`nosofs.vX.Y.Z` for the ROMS
    models, the FVCOM `source` for the FVCOM models, which names no NOS
    package version);
  - a fingerprint of NOAA's datum offset (field - zeta, static in time):
    mean, min and max per tile of a FINGERPRINT_TILES x FINGERPRINT_TILES
    split of the grid, over the cells deeper than DEEP_M (which never fall
    dry, so the set of cells does not change with the tide). It is a
    summary: a change of NOAA's offset only in water shallower than DEEP_M,
    or one that moves no tile's mean, min or max by FINGERPRINT_TOL_M, is
    not seen in it. Within a run the check is complete: the whole offset
    field of the first and last file is compared cell by cell, and that of
    every file in the gauge windows.
  - a hash of the model grid (Latitude, Longitude, h; not the mask, which
    follows wetting and drying in CIOFS): a new grid or
    bathymetry changes it. For the FVCOM models it is the only sign of a new
    configuration, as their version names no NOS package. In the Great
    Lakes the field is zeta itself (offset 0), so a change of LWD by NOAA
    could not be seen in the files; LWD is fixed on IGLD 1985.
A window whose files carry more than one model version or offset (checked
in the gauge windows of every file, and over the whole grid between the
first and last file), or no version at all, does not pass.

The generator, when it publishes the field (C2), must pool it with the same
wet test as block_means (including a finite field), so that the published
cell is the validated one.

Usage:
    python validate_ofs.py [--regions cbofs,tbofs] [--end YYYY-MM-DD] [--days 30]
        [--out DIR] [--cache DIR] [--gauges gauges.json] [--workers 8]

Exit status 1 when a region or one of its gauges errored; failing regions
are results, not errors.

Requires: numpy, h5py, fsspec (plus what generate_ofs_gribs.py imports).
"""

import argparse
import hashlib
import json
import math
import os
import re
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta, timezone

import numpy as np

import gauge_obs
import ofs_validation
import validate_datum as vd
from ofs_validation import GREAT_LAKES, field_for, load_report, passed  # noqa: F401 (re-exported)

S3_BASE = "https://noaa-nos-ofs-pds.s3.amazonaws.com"
# Leads checked per cycle: up to the next cycle, at least this many hours.
LEAD_SPAN_H = 6
# Values this large are fill values.
FILL_ABS = 1e3
# Range-read block size for the regulargrid files.
BLOCK_SIZE = 2 ** 19
# An accept_low that cites NOAA's offset at the cell (gauges.json
# `accept_low_offset_m`) applies only while the offset there is within this
# of the cited value.
# The per-gauge cap (accept_low_max_m) stays fixed within the tolerance: at
# most this much of the cap is then unexplained, always on the safe side.
ACCEPT_LOW_OFFSET_TOL_M = 0.01
# At most this many pooled cells within the radius (nearest first) are read
# per gauge.
CANDIDATES = 400
# Files per process pool: each batch gets fresh workers, so the per-process
# range-read caches stay small. (ProcessPoolExecutor's max_tasks_per_child
# hangs on Python 3.12.3, 2026-12-24.)
BATCH_FILES = 120
# Datum offset fingerprint: tiles per side, the depth (m) of the cells it is
# taken over, and the tolerance within which two fingerprints (or two files'
# offsets) are the same (the offset differs by ~1e-7 m between files of one
# model version, 2026-12-24; wet/dry changes the cells where it is finite,
# CIOFS by ~800 of 400k, hence the deep cells only).
FINGERPRINT_TILES = 32
# The static grid variables: hashed for the binding, and compared in the
# gauge windows of every file.
GRID_VARS = ("Latitude", "Longitude", "h")
DEEP_M = 10.0
FINGERPRINT_TOL_M = 0.005


def binding_problem(mid, version, fingerprint, report, now=None):
    """None when a file with this model version and offset fingerprint (with
    grid_sha256) is what `mid` passed validation with; else why not. NOAA
    upgrading a model, regridding it or changing its datum offset makes the
    pass no longer apply until the region is validated again."""
    r = passed(mid, report, now)
    if r is None:
        return (f"no validated pass in the report (or older than "
                f"{ofs_validation.PASS_MAX_AGE_DAYS} days)")
    if version != r["model_version"]:
        return f"model version {version!r}, validated {r['model_version']!r}"
    if not same_offset(r["datum_offset"], fingerprint):
        return "grid or datum offset differs from the validated one"
    return None


def schedule(m, start, end):
    """[(file date, cycle, lead, valid unix s)] of the files to read: every
    cycle from the day before `start`, leads from the first forecast hour up
    to the next cycle (at least LEAD_SPAN_H), valid time in [start, end).
    A valid time two files share is taken from the shorter lead."""
    step = int(m["forecast_step_hours"])
    first = max(int(m.get("first_forecast_hour", 0)), step)
    span = max(LEAD_SPAN_H, 24 // len(m["cycles"]))
    leads = list(range(first, span + 1, step))
    out = {}
    day = (start - timedelta(days=1)).replace(hour=0, minute=0, second=0, microsecond=0)
    while day < end:
        for cyc in m["cycles"]:
            for lead in leads:
                vt = day + timedelta(hours=int(cyc) + lead)
                if not (start <= vt < end):
                    continue
                key = vt.timestamp()
                if key not in out or lead < out[key][2]:
                    out[key] = (day, cyc, lead, key)
        day += timedelta(days=1)
    return [out[k] for k in sorted(out)]


def sample_step_h(m):
    """Hours between the model samples of a complete window."""
    return int(m["forecast_step_hours"])


def file_url(mid, day, cyc, lead):
    return (f"{S3_BASE}/{mid}/netcdf/{day:%Y/%m/%d}/"
            f"{mid}.t{cyc}z.{day:%Y%m%d}.regulargrid.f{lead:03d}.nc")


def _text(v):
    return v.decode("utf-8", "replace") if isinstance(v, bytes) else str(v)


def model_version(attrs):
    """Model version of an OFS file from its global attributes: the NOS
    package (`nosofs.vX.Y.Z` in `code_dir`, ROMS models), else the FVCOM
    `source` (e.g. FVCOM_4.4.7), else None."""
    code = _text(attrs.get("code_dir", ""))
    hit = re.search(r"nosofs\.v\d+(?:\.\d+)*", code)
    if hit:
        return hit.group(0)
    src = _text(attrs.get("source", "")).strip()
    return src or None


def offset_fingerprint(field, zeta, mask, depth, tiles=FINGERPRINT_TILES):
    """NOAA's datum offset (field - zeta) of one file: the mean offset (mm)
    per tile of a tiles x tiles split of the grid, over the masked cells
    deeper than DEEP_M (all masked cells when there is no depth), None for
    a tile without such cells; plus the number of those cells and the
    offset's min and max."""
    off = _clean(field) - _clean(zeta)
    deep = np.asarray(mask, bool)
    if depth is not None:
        with np.errstate(invalid="ignore"):
            deep = deep & (np.asarray(depth, dtype=np.float64) > DEEP_M)
    off = np.where(deep, off, np.nan)
    ok = np.isfinite(off)
    grid = []
    for rows in np.array_split(np.arange(off.shape[0]), tiles):
        line = []
        for cols in np.array_split(np.arange(off.shape[1]), tiles):
            t, k = off[np.ix_(rows, cols)], ok[np.ix_(rows, cols)]
            line.append([round(float(f(t[k])), 3) for f in (np.mean, np.min, np.max)] if k.any() else None)
        grid.append(line)
    return {"cells": int(ok.sum()), "deep_m": DEEP_M, "tile_stats": ["mean", "min", "max"],
            "min_m": round(float(off[ok].min()), 3) if ok.any() else None,
            "max_m": round(float(off[ok].max()), 3) if ok.any() else None,
            "tiles": grid}


def same_offset(a, b, tol=FINGERPRINT_TOL_M):
    """True when two offset fingerprints describe the same offset grid on
    the same model grid: every tile within tol (a tile with a value in one
    and none in the other differs)."""
    if not a or not b or a.get("grid_sha256") != b.get("grid_sha256"):
        return False
    ta, tb = a.get("tiles") or [], b.get("tiles") or []
    if len(ta) != len(tb) or any(len(x) != len(y) for x, y in zip(ta, tb)):
        return False
    for x, y in zip(ta, tb):
        for p, q in zip(x, y):
            if (p is None) != (q is None):
                return False
            if p is not None and (len(p) != len(q) or any(abs(u - v) > tol for u, v in zip(p, q))):
                return False
    for k in ("min_m", "max_m"):
        if (a.get(k) is None) != (b.get(k) is None) or (a.get(k) is not None and abs(a[k] - b[k]) > tol):
            return False
    return True


def same_offset_field(a, b, tol=FINGERPRINT_TOL_M):
    """True when two whole offset fields (NaN where not defined) agree within
    tol on every cell defined in both."""
    if a is None or b is None or a.shape != b.shape:
        return False
    with np.errstate(invalid="ignore"):
        return bool(np.nanmax(np.abs(a - b), initial=0.0) <= tol)


def _clean(a):
    a = np.asarray(a, dtype=np.float64)
    return np.where(np.isfinite(a) & (np.abs(a) < FILL_ABS), a, np.nan)


def block_means(field, zeta, u, v, mask, depth, ps, min_depth, offsets=False):
    """Pooled values of the whole ps x ps blocks of a native window (window
    aligned to the blocks), as generate_ofs_gribs.process_model pools water
    level: mean of the native cells with a mask, finite currents, finite
    zeta and zeta + depth > min_depth. depth: bathymetry with its fill
    already NaN (a NaN depth is dry, as in the generator), or None when the
    file has none (no depth test)."""
    field, zeta, u, v = _clean(field), _clean(zeta), _clean(u), _clean(v)
    wet = mask.astype(bool) & np.isfinite(u) & np.isfinite(v) & np.isfinite(zeta) & np.isfinite(field)
    if depth is not None:
        with np.errstate(invalid="ignore"):
            wet &= zeta + np.asarray(depth, dtype=np.float64) > min_depth
    ny, nx = field.shape
    pny, pnx = ny // ps, nx // ps
    f = np.where(wet, field, 0.0)[:pny * ps, :pnx * ps].reshape(pny, ps, pnx, ps)
    w = wet[:pny * ps, :pnx * ps].reshape(pny, ps, pnx, ps)
    n = w.sum(axis=(1, 3))
    with np.errstate(invalid="ignore", divide="ignore"):
        means = np.where(n > 0, f.sum(axis=(1, 3)) / np.maximum(n, 1), np.nan)
    if not offsets:
        return means
    # offsets: also the min and max of NOAA's offset (field - zeta) over the
    # cells pooled, per block (NaN where none).
    off = (field - zeta)[:pny * ps, :pnx * ps].reshape(pny, ps, pnx, ps)
    lo = np.where(w, off, np.inf).min(axis=(1, 3))
    hi = np.where(w, off, -np.inf).max(axis=(1, 3))
    return means, np.where(n > 0, lo, np.nan), np.where(n > 0, hi, np.nan)


def _open(url):
    import fsspec
    import h5py
    f = fsspec.open(url, block_size=BLOCK_SIZE, cache_type="blockcache").open()
    try:
        return f, h5py.File(f, "r")
    except Exception:
        f.close()
        raise


def read_windows(url, var, windows):
    """Native (field, zeta, u, v, mask, (Latitude, Longitude, h)) of each
    window (j0, j1, i0, i1) of one file, plus its model version; None when the file is missing. The
    mask is read per file (in CIOFS it follows wetting and drying);
    region_series uses that of the cycle's first file read, as the generator
    uses its cycle's first file. The offset fingerprint is read by OfsGrid (first and last file
    of the window)."""
    try:
        f, h = _open(url)
    except FileNotFoundError:
        return None
    try:
        out = []
        for j0, j1, i0, i1 in windows:
            z = h["zeta"][0, j0:j1, i0:i1]
            fld = z if var == "zeta" else h[var][0, j0:j1, i0:i1]
            mask = h["mask"][j0:j1, i0:i1] if "mask" in h else np.ones(z.shape, bool)
            geo = tuple(h[n][j0:j1, i0:i1] if n in h else None for n in GRID_VARS)
            out.append((fld, z, h["u_eastward"][0, 0, j0:j1, i0:i1],
                        h["v_northward"][0, 0, j0:j1, i0:i1], mask, geo))
        return out, model_version(dict(h.attrs))
    finally:
        h.close()
        f.close()


def _read_job(args):
    url, var, windows = args
    try:
        return read_windows(url, var, windows)
    except Exception as e:  # a bad file only thins the series
        return f"{type(e).__name__}: {e}"


def read_static(url, var):
    """lat, lon, mask, depth (fill -> NaN), model version, offset fingerprint
    (with grid_sha256), NOAA's offset (var - zeta) and the raw static grid
    variables of one regulargrid file."""
    f, h = _open(url)
    try:
        lat = h["Latitude"][:].astype(np.float64)
        lon = h["Longitude"][:].astype(np.float64)
        mask = h["mask"][:].astype(bool) if "mask" in h else np.ones(lat.shape, bool)
        depth = None
        if "h" in h:
            depth = h["h"][:].astype(np.float64)
            fill = h["h"].attrs.get("_FillValue")
            if fill is not None:
                depth[depth == float(np.ravel(fill)[0])] = np.nan
        fld, zeta = h[var][0], h["zeta"][0]
        fp = offset_fingerprint(fld, zeta, mask, depth)
        off = (_clean(fld) - _clean(zeta)).astype(np.float32)
        sha = hashlib.sha256()
        raw = {}
        for name in GRID_VARS:
            if name in h:
                raw[name] = h[name][:]
                sha.update(name.encode() + np.ascontiguousarray(raw[name]).tobytes())
        fp["grid_sha256"] = sha.hexdigest()
        return (lat, lon, mask, depth, model_version(dict(h.attrs)), fp, off, raw)
    finally:
        h.close()
        f.close()


class OfsGrid:
    """Native and pooled grid of a model, as the generator builds them."""

    def __init__(self, mid, m, files):
        import generate_ofs_gribs as gofs
        self.mid, self.m = mid, m
        self.min_depth = gofs.WL_MIN_DEPTH_M
        self.var = field_for(mid)[0]
        got = None
        for day, cyc, lead, _ in files:
            try:
                got = self._read_static(file_url(mid, day, cyc, lead))
                break
            except Exception as e:  # missing or unreadable: try the next file
                print(f"    {mid} grid {day:%Y%m%d} t{cyc}z f{lead:03d}: {type(e).__name__}: {e}",
                      file=sys.stderr)
        if got is None:
            raise RuntimeError(f"{mid}: no readable file in the window")
        lat, lon, self.mask, self.depth, self.version, self.fingerprint, self.offset, self.raw = got
        lon = np.where(lon > 180, lon - 360, lon)
        if lat[-1, 0] < lat[0, 0] or lon[0, -1] < lon[0, 0]:
            raise ValueError(f"{mid}: grid not stored south-north / west-east")
        nr = gofs._native_spacing(lat, lon, mid)
        ps = gofs._pool_step(nr, m.get("target_res_deg", gofs.DEFAULT_RES_DEG))
        lat_p = gofs._pool_mean(lat, ps)
        while lat_p.size > 200_000:  # the generator's cap
            ps *= 2
            lat_p = gofs._pool_mean(lat, ps)
        self.ps = ps
        self.lat_p, self.lon_p = lat_p, gofs._pool_mean(lon, ps)

    def _read_static(self, url):
        return read_static(url, self.var)

    def same_grid(self, window, geo):
        """True when a file's static grid variables in `window` are those of
        the first file (bit for bit)."""
        j0, j1, i0, i1 = window
        for name, part in zip(GRID_VARS, geo):
            ref = self.raw.get(name)
            if (ref is None) != (part is None):
                return False
            if ref is not None and not np.array_equal(ref[j0:j1, i0:i1], part, equal_nan=True):
                return False
        return True

    def last_fingerprint(self, files):
        """Version, offset fingerprint and whole offset field of the last
        readable file."""
        for day, cyc, lead, _ in reversed(files):
            try:
                got = self._read_static(file_url(self.mid, day, cyc, lead))
                return got[4], got[5], got[6]
            except Exception as e:
                print(f"    {self.mid} last file {day:%Y%m%d} t{cyc}z f{lead:03d}: {type(e).__name__}: {e}",
                      file=sys.stderr)
        return None, None, None

    def radius(self, gauge):
        dlat = abs(self.lat_p[1, 0] - self.lat_p[0, 0]) * 111.2
        dlon = abs(self.lon_p[0, 1] - self.lon_p[0, 0]) * 111.2 * math.cos(math.radians(gauge["lat"]))
        r = max(vd.MAX_KM, vd.MAX_CELLS * math.hypot(dlat, dlon))
        if gauge.get("max_km"):
            r = max(r, float(gauge["max_km"]))
        return r

    def candidates(self, gauge):
        """The pooled cells within the radius (at most CANDIDATES), nearest
        first, and the native window (block aligned) that holds them."""
        d = vd.km(gauge["lat"], gauge["lon"], self.lat_p, self.lon_p)
        r = self.radius(gauge)
        inside = np.flatnonzero(d.ravel() <= r)
        order = inside[np.argsort(d.flat[inside], kind="stable")][:CANDIDATES]
        cells = [np.unravel_index(k, d.shape) for k in order]
        if not cells:
            return None
        bj = [c[0] for c in cells]
        bi = [c[1] for c in cells]
        b0j, b1j, b0i, b1i = min(bj), max(bj) + 1, min(bi), max(bi) + 1
        ps = self.ps
        return {"cells": [(int(j), int(i), float(d[j, i])) for j, i in cells],
                "block0": (b0j, b0i),
                "window": (b0j * ps, b1j * ps, b0i * ps, b1i * ps)}


def offsets_changed(ref, offs, tol=FINGERPRINT_TOL_M):
    """True when a file's offsets `offs` differ by more than tol from the
    reference `ref` (one array per gauge window) on a cell defined in both.
    A cell without a reference (dry in the earlier files) takes it from this
    file and keeps it through later dry spells; `ref` is updated in place."""
    changed = False
    for r, o in zip(ref, offs):
        with np.errstate(invalid="ignore"):
            if np.nanmax(np.abs(o - r), initial=0.0) > tol:
                changed = True
        new = np.isnan(r) & np.isfinite(o)
        r[new] = o[new]
    return changed


def _read_all(files, jobs, workers):
    """(file, result) of every job, read in batches of BATCH_FILES, each by a
    fresh process pool."""
    for k in range(0, len(jobs), BATCH_FILES):
        with ProcessPoolExecutor(max_workers=workers) as ex:
            yield from zip(files[k:k + BATCH_FILES], ex.map(_read_job, jobs[k:k + BATCH_FILES]))


def region_series(mid, grid, gauges, files, workers):
    """Per gauge: {t, values (steps, candidates)} and the model versions seen."""
    var = field_for(mid)[0]
    cands = {g["id"]: grid.candidates(g) for g in gauges}
    ids = [i for i, c in cands.items() if c]
    windows = [cands[i]["window"] for i in ids]
    jobs = [(file_url(mid, day, cyc, lead), var, windows) for day, cyc, lead, _ in files]
    ts, vals, versions, missing, bad = [], {i: [] for i in ids}, {}, 0, 0
    # Per gauge and candidate: min and max of NOAA's offset over the native
    # cells scored, across the window (for accept_low_offset_m).
    off_lo = {i: np.full(len(cands[i]["cells"]), np.inf) for i in ids}
    off_hi = {i: np.full(len(cands[i]["cells"]), -np.inf) for i in ids}
    offset_changed, grid_changed = 0, 0
    # NOAA's offset in the gauge windows must be that of the first file, whose
    # fingerprint the report stores.
    ref_off = [grid.offset[w[0]:w[1], w[2]:w[3]].astype(np.float64) for w in windows]
    cycle_mask = {}

    def no_value(vt):
        # A scheduled step without a usable file: NaN, so the share of valid
        # steps (pick_cell) is over the whole schedule.
        ts.append(vt)
        for i in ids:
            vals[i].append([np.nan] * len(cands[i]["cells"]))

    for (day, cyc, lead, vt), got in _read_all(files, jobs, workers):
        if got is None:
            missing += 1
            no_value(vt)
            continue
        if isinstance(got, str):
            bad += 1
            no_value(vt)
            print(f"    {mid} {day:%Y%m%d} t{cyc}z f{lead:03d}: {got}", file=sys.stderr)
            continue
        arrays, version = got
        versions[version] = versions.get(version, 0) + 1
        if any(a[0].shape != (w[1] - w[0], w[3] - w[2]) or not grid.same_grid(w, a[5])
               for a, w in zip(arrays, windows)):
            # Not scored, and the window is not one model state: no pass.
            grid_changed += 1
            no_value(vt)
            print(f"    {mid} {day:%Y%m%d} t{cyc}z f{lead:03d}: grid differs from the first file", file=sys.stderr)
            continue
        offs = [_clean(a[0]) - _clean(a[1]) for a in arrays]
        if offsets_changed(ref_off, offs):
            offset_changed += 1
        # The mask of the cycle's first file read (files come in valid-time
        # order, so that is its shortest lead), as the generator keeps it.
        # Not the same file in two cases, checked without effect (2026-12-25):
        # the Great Lakes generator starts at f000 (masks of f000, f001 and
        # f006 are identical), and the window's first, partial cycle (one
        # step, 00Z at +6 h; only CIOFS has a mask that follows the tide).
        masks = cycle_mask.setdefault((day, cyc), [a[4] for a in arrays])
        ts.append(vt)
        for i, (fld, z, u, v, _, _), mask in zip(ids, arrays, masks):
            c = cands[i]
            j0, j1, i0, i1 = c["window"]
            depth = grid.depth[j0:j1, i0:i1] if grid.depth is not None else None
            pooled, lo, hi = block_means(fld, z, u, v, mask, depth, grid.ps, grid.min_depth, offsets=True)
            b0j, b0i = c["block0"]
            at = tuple(np.array([(j - b0j, k - b0i) for j, k, _ in c["cells"]]).T)
            vals[i].append(list(pooled[at]))
            off_lo[i] = np.fmin(off_lo[i], lo[at])
            off_hi[i] = np.fmax(off_hi[i], hi[at])
    series = {i: {"t": np.array(ts),
                  "v": np.array(vals[i], dtype=np.float64).reshape(len(ts), len(cands[i]["cells"])),
                  "cells": cands[i]["cells"],
                  "off_range": np.column_stack([np.where(np.isfinite(off_lo[i]), off_lo[i], np.nan),
                                                np.where(np.isfinite(off_hi[i]), off_hi[i], np.nan)])}
              for i in ids}
    return series, versions, {"files": len(files), "missing": missing, "unreadable": bad,
                              "offset_changed": offset_changed, "grid_changed": grid_changed}


def pick_cell(s, grid):
    """Nearest candidate cell with a value at >= MIN_VALID_FRACTION of the
    steps: {t, v, lat, lon, km} or None."""
    if s["v"].size == 0:
        return None
    frac = np.isfinite(s["v"]).mean(axis=0)
    for k, (j, i, d) in enumerate(s["cells"]):
        if frac[k] >= vd.MIN_VALID_FRACTION:
            rng = s.get("off_range")
            return {"t": s["t"], "v": s["v"][:, k], "lat": float(grid.lat_p[j, i]),
                    "lon": float(grid.lon_p[j, i]), "km": d, "cell": (j, i),
                    "off_range": None if rng is None or not np.isfinite(rng[k]).all()
                    else (float(rng[k][0]), float(rng[k][1]))}
    return None


def cell_offset(grid, cell):
    """(mean, min, max) of NOAA's offset (field - zeta, first file) over the
    masked (water, first file) native cells of a pooled cell; None where it
    has none. block_means scores a subset of these cells (finite currents,
    zeta + depth above min_depth, per file), so a check on the offset of the
    scored samples uses the min and max: every subset lies between them."""
    j, i = cell
    sl = (slice(j * grid.ps, (j + 1) * grid.ps), slice(i * grid.ps, (i + 1) * grid.ps))
    block = np.asarray(grid.offset[sl], dtype=np.float64)
    ok = np.isfinite(block) & np.asarray(grid.mask[sl]).astype(bool)
    if not ok.any():
        return None
    return float(block[ok].mean()), float(block[ok].min()), float(block[ok].max())


def accept_low_reason(gauge, offset, tol=ACCEPT_LOW_OFFSET_TOL_M):
    """(accept_low reason or None, note). A reason that cites NOAA's offset at
    the cell (`accept_low_offset_m`) applies only while every native cell of
    the scored cell (`offset`: mean, min, max over the first file's water
    cells and every cell scored in the window) is within tol of the cited
    value. A cited value that is not a finite number withholds the reason."""
    reason = gauge.get("accept_low")
    if not reason or "accept_low_offset_m" not in gauge:
        return reason, None
    want = gauge["accept_low_offset_m"]
    try:
        ok = isinstance(want, (int, float)) and not isinstance(want, bool) and math.isfinite(float(want))
    except OverflowError:  # an int too large for a float
        ok = False
    if not ok:
        return None, f"accept_low not applied: accept_low_offset_m {want!r} is not a number"
    if offset is not None:
        _, lo, hi = offset
        # Unrounded, with a margin for float32 offsets (~1e-7 m) so exactly tol
        # passes; a NaN fails.
        if all(abs(x - float(want)) <= tol + 1e-6 for x in (lo, hi)):
            return reason, None
    got = "none" if offset is None else f"{offset[1]:.3f}..{offset[2]:.3f} m"
    return None, f"accept_low not applied: offset at the cell is {got}, the reason cites {float(want):.3f} m"


def validate_region(mid, m, gauges, start, end, cache_dir, workers):
    var, vdatum, coops_datum = field_for(mid)
    files = schedule(m, start, end)
    grid = OfsGrid(mid, m, files)
    series, versions, counts = region_series(mid, grid, [g for g in gauges if g.get("use", True)],
                                             files, workers)
    expected = (end - start).total_seconds() / 3600 / sample_step_h(m)
    rows = []
    for gauge in gauges:
        row = {"id": gauge["id"], "name": gauge.get("name", ""), "source": gauge["source"]}
        if not gauge.get("use", True):
            row.update(verdict="excluded", reasons=[gauge.get("reason", "")])
            rows.append(row)
            continue
        if gauge["source"] != "coops" or str(gauge.get("datum", "")).upper() != coops_datum:
            row.update(verdict="error", reasons=[f"gauge must be a coops gauge on {coops_datum}, is "
                                                 f"{gauge['source']} on {gauge.get('datum')!r}"])
            rows.append(row)
            continue
        try:
            ms = pick_cell(series[gauge["id"]], grid) if gauge["id"] in series else None
            if ms is None:
                why = ("no model file read" if gauge["id"] in series and series[gauge["id"]]["v"].size == 0
                       else "no published cell with a value nearby")
                row.update(verdict="no cell", reasons=[why])
                rows.append(row)
                continue
            # An hour either side, so the first and last model steps have observations around them.
            to, vo, datums = gauge_obs.observations(gauge, start - timedelta(hours=1),
                                                    end + timedelta(hours=1), cache_dir)
            row.update(vd.score(ms["t"], ms["v"], to, vo, expected, var, None, min_bias=-vd.OFFICIAL_MIN_M))
            first = cell_offset(grid, ms["cell"])
            if ms.get("off_range") is not None:
                # Every cell scored in the window, and the first file's masked
                # cells when it has any (the mean is only reported).
                lo, hi = ms["off_range"]
                offset = ((None, lo, hi) if first is None
                          else (first[0], min(first[1], lo), max(first[2], hi)))
            else:
                offset = None  # without the scored cells' range, a cited offset is not checked
            reason, note = accept_low_reason(gauge, offset)
            row = vd.accept_low(row, reason, gauge.get("accept_low_max_m", vd.ACCEPT_LOW_MAX_M))
            if note and row["verdict"] == "fail" and row.get("below_floor"):
                row["reasons"] = row["reasons"] + [note]
            row.update(km=round(ms["km"], 2), cell=[round(ms["lat"], 5), round(ms["lon"], 5)],
                       obs_datums=sorted(datums),
                       cell_offset_m=None if offset is None or offset[0] is None else round(offset[0], 3),
                       cell_offset_range_m=None if offset is None else [round(x, 3) for x in offset[1:]])
        except Exception as e:
            traceback.print_exc()
            row.update(verdict="error", reasons=[f"{type(e).__name__}: {e}"])
        print(f"  {mid} {gauge['id']}: {row['verdict']} bias {vd.fmt(row.get('bias_m'))} "
              f"p95 {vd.fmt(row.get('p95_calm_m'))} n {row.get('n', 0)}", file=sys.stderr)
        rows.append(row)
    listed = sum(1 for g in gauges if g.get("use", True))
    verdict = vd.region_verdict(rows, listed)
    if verdict != "fail" and any(r["verdict"] == "error" for r in rows):
        # A gauge that could not be checked may be one with too much water.
        verdict = "gauge error"
    last_version, last_fp, last_off = grid.last_fingerprint(files)
    if last_off is not None and not same_offset_field(grid.offset, last_off):
        counts["offset_changed"] += 1
    versions.setdefault(grid.version, 0)
    if last_version is not None:
        versions.setdefault(last_version, 0)
    region, binding = binding_verdict(verdict, versions, counts["offset_changed"] + counts["grid_changed"],
                                      grid.fingerprint, last_fp, (end - start).days)
    version = next(iter(versions)) if len(versions) == 1 else None
    return {"verdict": region, "gauges_verdict": verdict, "binding": binding,
            "window_days": (end - start).days, "field": var,
            "vertical_datum": vdatum, "datum_method": "provider_field", "model_version": version,
            "model_versions_seen": {str(k): n for k, n in versions.items()},
            "datum_offset": grid.fingerprint if binding == "ok" else None,
            "pool_step": grid.ps, **counts, "gauges": rows}


def binding_verdict(gauges_verdict, versions, offset_changed, first_fp, last_fp, days=vd.WINDOW_DAYS):
    """(region verdict, binding) from the gauges' verdict and what the pass
    would be bound to. binding: "ok", "mixed versions", "unknown model
    version", "offset not verified" or a window shorter than WINDOW_DAYS
    (a trial run); anything but "ok" keeps the region
    from passing. A gauge fail stays "fail" whatever the binding.
    offset_changed: files whose offset or grid differed from the first."""
    if len(versions) > 1 or offset_changed or (last_fp is not None and not same_offset(first_fp, last_fp)):
        binding = "mixed versions"
    elif None in versions:
        binding = "unknown model version"
    elif last_fp is None:
        binding = "offset not verified"
    elif days < vd.WINDOW_DAYS:
        binding = f"window shorter than {vd.WINDOW_DAYS} days"
    else:
        binding = "ok"
    if binding == "ok" or gauges_verdict == "fail":
        return gauges_verdict, binding
    return binding, binding


def dump_report(report):
    """The report as JSON, indented, with each fingerprint's tile rows on one
    line each (a 32 x 32 grid of [mean, min, max] would be ~3000 lines)."""
    rows = {}
    regions = {}
    for rid, res in report.get("regions", {}).items():
        fp = res.get("datum_offset")
        if fp and fp.get("tiles"):
            keys = []
            for k, row in enumerate(fp["tiles"]):
                key = f"@@{rid}:{k}@@"
                rows[key] = json.dumps(row, separators=(",", ":"))
                keys.append(key)
            res = {**res, "datum_offset": {**fp, "tiles": keys}}
        regions[rid] = res
    text = json.dumps({**report, "regions": regions}, indent=1)
    for key, row in rows.items():
        text = text.replace(json.dumps(key), row, 1)
    return text + "\n"


def region_markdown(rid, res, start, end):
    vers = ", ".join(f"{k} ({n} files)" for k, n in res.get("model_versions_seen", {}).items()) or "–"
    extra = ""
    if res.get("gauges_verdict") not in (None, res["verdict"]) or res.get("binding") not in (None, "ok"):
        extra = f" (gauges: {res.get('gauges_verdict')}; binding: {res.get('binding')})"
    lines = [f"### {rid}: {res['verdict']}{extra}", "",
             f"`{res.get('field', '–')}` on {str(res.get('vertical_datum', '–')).upper()}, "
             f"{start:%Y-%m-%d} to {end:%Y-%m-%d}; model {vers}; files missing "
             f"{res.get('missing', 0)} of {res.get('files', 0)}, unreadable {res.get('unreadable', 0)}. "
             "r = model − observed (m), r > 0 is too much water.", "",
             "| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    f = vd.fmt
    for g in res.get("gauges", []):
        lines.append("| {id} | {name} | {km} | {n} | {bias} | {minb} | {med} | {drmse} | {p95} | {sd} | {amp} | {lag} | {v} |".format(
            id=g["id"], name=g.get("name", ""), km=f(g.get("km"), "{:.1f}"), n=g.get("n", 0),
            bias=f(g.get("bias_m")), minb=f(g.get("min_bias_m")), med=f(g.get("median_m")),
            drmse=f(g.get("drmse_m"), "{:.2f}"), p95=f(g.get("p95_calm_m")), sd=g.get("storm_days", "–"),
            amp=f(g.get("amp_ratio"), "{:.2f}"), lag=f(g.get("lag_min"), "{:+d}"),
            v=g["verdict"] + (": " + "; ".join(g["reasons"]) if g.get("reasons") else "")
            + ("; warning: " + "; ".join(g["warnings"]) if g.get("warnings") else "")))
    return "\n".join(lines) + "\n"


def main():
    import generate_ofs_gribs as gofs
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    p.add_argument("--regions", help="comma-separated model ids (default: all with gauges)")
    p.add_argument("--end", help="end of the window (UTC date, exclusive), default: yesterday 00Z")
    p.add_argument("--days", type=int, default=vd.WINDOW_DAYS)
    p.add_argument("--out", default="/tmp/validate_ofs")
    p.add_argument("--cache", default="/tmp/validate_ofs/cache")
    p.add_argument("--gauges", default=vd.DEFAULT_GAUGES)
    p.add_argument("--workers", type=int, default=8)
    a = p.parse_args()

    today = datetime.now(timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)
    end = (datetime.strptime(a.end, "%Y-%m-%d").replace(tzinfo=timezone.utc) if a.end
           else today - timedelta(days=1))
    start = end - timedelta(days=a.days)
    with open(a.gauges) as f:
        all_gauges = json.load(f)["regions"]
    known = [mid for mid in gofs.MODELS if mid in all_gauges]
    wanted = a.regions.split(",") if a.regions else known
    if set(wanted) - set(known):
        p.error(f"unknown model(s) or no gauges: {', '.join(sorted(set(wanted) - set(known)))}")
    os.makedirs(a.out, exist_ok=True)

    summary = {}
    md = [f"## Gauge check of the NOAA OFS chart-datum water level ({start:%Y-%m-%d} to {end:%Y-%m-%d})", ""]
    for mid in wanted:
        print(f"=== {mid}", file=sys.stderr)
        try:
            res = validate_region(mid, gofs.MODELS[mid], all_gauges[mid], start, end, a.cache, a.workers)
        except Exception as e:
            traceback.print_exc()
            res = {"verdict": f"error: {type(e).__name__}: {e}", "gauges": []}
        summary[mid] = res
        md.append(region_markdown(mid, res, start, end))
    with open(os.path.join(a.out, "ofs_waterlevel.json"), "w") as f:
        f.write(dump_report({"start": start.isoformat(), "end": end.isoformat(), "regions": summary}))
    with open(os.path.join(a.out, "ofs_waterlevel.md"), "w") as f:
        f.write("\n".join(md))
    print("\n".join(f"{rid:10s} {s['verdict']}" for rid, s in summary.items()))
    if any(s["verdict"].startswith("error") or s["verdict"] == "gauge error"
           or any(g.get("verdict") == "error" for g in s.get("gauges", [])) for s in summary.values()):
        sys.exit(1)


if __name__ == "__main__":
    main()
