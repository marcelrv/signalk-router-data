#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Mean water level (`zeta`) of MET Norway NorKyst v3 per native cell over a
window of whole hours, for the NorKyst LAT separation (#54, model_mean).

Reads the best-estimate aggregation over OPeNDAP (the same dataset the water-
level files come from; its time axis keeps the analysis hours of every past
run, hourly since 2024-01-01). Every hour of the window must be on the axis,
and a cell gets a mean only when it is finite at every hour (a wet cell; the
model has no wetting/drying).

The mean is then put on each region's water-level grid with the generator's
own regridder (generate_norkyst_gribs: the region's source window, Delaunay
triangles between grid neighbours, nearest wet cell as fallback), so the
separation grid agrees node for node with the water-level file. Regridding is
linear, so the regridded mean is the mean of the regridded levels.

Output (`.npz`, pinned by sha256 in norkyst_mean.json):
  mean_mm        int16 (Y, X), native grid, mean of zeta in millimetres,
                 NODATA_MM = no value
  <rid>__mean_mm int16 (nj, ni), the mean on region <rid>'s water-level grid
  <rid>__grid    float64 [lat0, lon0, inc_lat, inc_lon, ni, nj] of that grid
  grid_sha256    sha256 over the aggregation's lon, lat and h (float64, C order),
                 the exact grid the mean was made on
  model_fingerprint  norkyst.model_fingerprint (lon, lat, sea mask): what the
                 pin's model_fingerprint must be, checked against the live model
  start, end     window, ISO UTC (end exclusive); hours  number of hours
  dataset        the OPeNDAP URL

A full year (8760 hours, the whole 1148 x 2747 grid) takes about an hour.
--native IN.npz takes the native mean of an earlier run and only redoes the
regions (after a change of a region's box or resolution).

Usage:
    python norkyst_mean.py --start 2025-11-01 --end 2026-11-01 OUT.npz
    python norkyst_mean.py --native OLD.npz OUT.npz

Requires: numpy, scipy, netCDF4 (with OPeNDAP).
"""

import argparse
import os
import sys
import time
from datetime import datetime, timedelta, timezone

import netCDF4
import numpy as np

from generate_dcsm_gribs import build_regridder, target_axes
from generate_norkyst_gribs import REGIONS, crop_window, stuck_cells
from norkyst import DATASET_URL, MASK_HOURS_BACK, grid_sha256, model_fingerprint
from waterlevel import regrid_wet

HOURS_PER_REQUEST = 12
# Hours one worker sums before it hands back, and parallel workers (each its
# own OPeNDAP connection: thredds.met.no serves 4-25 MB/s per connection).
HOURS_PER_BLOCK = 72
WORKERS = 4
NODATA_MM = -32768


def _read(var, a, b, tries=4):
    for k in range(tries):
        try:
            return np.ma.filled(var[a:b].astype(np.float64), np.nan)
        except Exception as e:  # noqa: BLE001  (OPeNDAP errors come in many types)
            if k == tries - 1:
                raise
            print(f"retry {a}..{b}: {e}", file=sys.stderr)
            time.sleep(10 * (k + 1))


def window_indices(t: np.ndarray, start: datetime, end: datetime) -> np.ndarray:
    """Indices of the window's hours on the time axis; fails if one is missing."""
    want = np.arange(start.timestamp(), end.timestamp(), 3600.0)
    idx = np.searchsorted(t, want)
    ok = (idx < t.size) & (np.abs(t[np.minimum(idx, t.size - 1)] - want) < 1.0)
    if not ok.all():
        missing = [datetime.fromtimestamp(x, timezone.utc).isoformat() for x in want[~ok][:5]]
        raise RuntimeError(f"{(~ok).sum()} hours of the window are not on the time axis, e.g. {missing}")
    return idx


_worker_ds = None


def _block_sums(block):
    """(a, b, sum of zeta, count of finite values) over hours a..b-1, in a worker."""
    global _worker_ds
    a, b = block
    if _worker_ds is None:
        _worker_ds = netCDF4.Dataset(DATASET_URL)
        _worker_ds.set_auto_mask(True)
    zeta = _worker_ds["zeta"]
    total = np.zeros(zeta.shape[1:], np.float64)
    finite = np.zeros(zeta.shape[1:], np.int32)
    for c in range(a, b, HOURS_PER_REQUEST):
        z = _read(zeta, c, min(c + HOURS_PER_REQUEST, b))
        ok = np.isfinite(z)
        total += np.where(ok, z, 0.0).sum(axis=0)
        finite += ok.sum(axis=0)
    return a, b, total, finite


def native_mean(ds, start: datetime, end: datetime, checkpoint=None, fingerprint=None) -> tuple:
    """(mean_mm int16 with NODATA_MM, number of hours) over the window. With
    `checkpoint` (a path), the sums so far are saved there every 720 h and a
    run resumes from them when window and grid are the same."""
    units = ds["time"].units
    if not units.startswith("seconds since 1970-01-01"):
        raise RuntimeError(f"unexpected time units {units!r}")
    t = np.ma.filled(ds["time"][:], np.nan).astype(np.float64)
    idx = window_indices(t, start, end)
    if np.any(np.diff(idx) != 1):
        raise RuntimeError("the window's hours are not contiguous on the time axis")
    zeta = ds["zeta"]
    total = np.zeros(zeta.shape[1:], np.float64)
    finite = np.zeros(zeta.shape[1:], np.int32)
    first = int(idx[0])
    key = f"{start.isoformat()}|{end.isoformat()}|{fingerprint}"
    if checkpoint and os.path.exists(checkpoint):
        with np.load(checkpoint) as c:
            if str(c["key"]) == key:
                total, finite = c["total"], c["finite"]
                first = int(idx[0]) + int(c["done"])
                print(f"resuming at {first - int(idx[0])}/{idx.size} h", file=sys.stderr)
    t0 = time.time()
    stop = int(idx[-1]) + 1
    blocks = [(a, min(a + HOURS_PER_BLOCK, stop)) for a in range(first, stop, HOURS_PER_BLOCK)]
    import multiprocessing
    with multiprocessing.get_context("spawn").Pool(WORKERS) as pool:
        # imap keeps the blocks in order, so a checkpoint covers the first `done` hours
        for a, b, tot, fin in pool.imap(_block_sums, blocks):
            total += tot
            finite += fin
            done = b - int(idx[0])
            if done % 720 >= HOURS_PER_BLOCK and b != stop:
                continue
            print(f"{done}/{idx.size} h, {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
            if checkpoint:
                tmp = checkpoint + ".tmp.npz"
                np.savez(tmp, key=np.array(key), total=total, finite=finite, done=np.array(done))
                os.replace(tmp, checkpoint)
    wet = finite == idx.size
    mean_mm = np.full(total.shape, NODATA_MM, np.int16)
    mean_mm[wet] = np.round(total[wet] / idx.size * 1000.0).astype(np.int16)
    partial = int(((finite > 0) & ~wet).sum())
    print(f"native: {int(wet.sum())} wet cells, {partial} finite only part of the time (no value), "
          f"mean {mean_mm[wet].mean() / 1000:.3f} m", file=sys.stderr)
    return mean_mm, idx.size


# Stuck cells (closed basins in the model), as generate_norkyst_gribs drops
# them from each run's water level: judged over STUCK_SAMPLE_HOURS at
# STUCK_SAMPLES times spread over the window, and dropped from the mean when
# stuck in every sample (9 of 1.8 million wet cells, 2026-12-25).
STUCK_SAMPLES = 4
STUCK_SAMPLE_HOURS = 72


def stuck_in_samples(ds, wet, start: datetime, end: datetime) -> np.ndarray:
    """(ny, nx) bool: cells stuck_cells() calls stuck in every sample."""
    t = np.ma.filled(ds["time"][:], np.nan).astype(np.float64)
    step = (end - start) / STUCK_SAMPLES
    stuck = wet.copy()
    span = min(timedelta(hours=STUCK_SAMPLE_HOURS), step)  # inside the window
    for k in range(STUCK_SAMPLES):
        a0 = start + k * step
        idx = window_indices(t, a0, a0 + span)
        z = np.concatenate([_read(ds["zeta"], c, min(c + HOURS_PER_REQUEST, int(idx[-1]) + 1))
                            for c in range(int(idx[0]), int(idx[-1]) + 1, HOURS_PER_REQUEST)])
        stuck &= stuck_cells(z, wet)
    return stuck


def model_wet(ds) -> np.ndarray:
    """(ny, nx) bool: the model's sea cells, as generate_norkyst_gribs takes
    them (u and v finite), at the hour model_fingerprint reads. zeta must have
    the same mask."""
    k = ds["time"].shape[0] - MASK_HOURS_BACK  # the hour model_fingerprint takes its mask from
    masks = [~np.ma.getmaskarray(ds[v][k, 0] if v != "zeta" else ds[v][k])
             for v in ("u_eastward", "v_northward", "zeta")]
    if not (np.array_equal(masks[0], masks[1]) and np.array_equal(masks[0], masks[2])):
        raise RuntimeError("the land masks of u, v and zeta differ")
    return masks[0]


def region_means(mean_mm, lat, lon, sea, stuck, regions=REGIONS) -> dict:
    """{<rid>__mean_mm, <rid>__grid} for every region with a water level: the
    native mean regridded as generate_norkyst_gribs regrids zeta. The regridder
    is built on the model's sea cells (`sea`), and the `stuck` cells (no mean)
    are left out as the generator leaves them out, so a node's mean has the
    weights of its water level. Any other sea cell without a mean is refused."""
    out = {}
    if (sea.shape != mean_mm.shape) or ((mean_mm != NODATA_MM) & ~sea).any():
        raise ValueError("the mean has values on cells the model calls land")
    # A sea cell without a mean that is not stuck still takes part in the
    # forecasts, so a node next to it would get a mean of other weights.
    lost = sea & ~stuck & (mean_mm == NODATA_MM)
    if lost.any():
        raise ValueError(f"{int(lost.sum())} sea cells have no mean (not finite every hour) and are not stuck")
    has_mean = mean_mm != NODATA_MM
    metres = mean_mm.astype(np.float64) / 1000.0
    for rid, r in regions.items():
        if r.get("waterlevel", True) is False:
            continue
        rs, cs = crop_window(lat, lon, r["bounds"])
        wet = sea[rs, cs]
        lats, lons = target_axes(r["bounds"], r["target_res_lat_deg"], r["target_res_lon_deg"])
        mat, valid, _ = build_regridder(lat[rs, cs], lon[rs, cs], wet, lats, lons)
        values, ok = regrid_wet(mat, valid.ravel(), metres[rs, cs][wet], has_mean[rs, cs][wet])
        grid_mm = np.full(values.shape, NODATA_MM, np.int16)
        grid_mm[ok] = np.round(values[ok] * 1000.0).astype(np.int16)
        out[f"{rid}__mean_mm"] = grid_mm.reshape(len(lats), len(lons))
        out[f"{rid}__grid"] = np.array([lats[0], lons[0], r["target_res_lat_deg"], r["target_res_lon_deg"],
                                        len(lons), len(lats)], np.float64)
        print(f"{rid}: {int(ok.sum())} nodes, mean {values[ok].mean():.3f} m", file=sys.stderr)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", help="YYYY-MM-DD (UTC, inclusive)")
    ap.add_argument("--end", help="YYYY-MM-DD (UTC, exclusive)")
    ap.add_argument("--native", help="take the native mean and window from this earlier output")
    ap.add_argument("--checkpoint", help="save the sums here as it goes, and resume from them")
    ap.add_argument("out")
    args = ap.parse_args()
    if not args.native and not (args.start and args.end):
        ap.error("give --start and --end, or --native")

    ds = netCDF4.Dataset(DATASET_URL)
    ds.set_auto_mask(True)
    grid_sha = grid_sha256(ds)
    fingerprint = model_fingerprint(ds)
    if args.native:
        old = np.load(args.native)
        if "model_fingerprint" in old:
            if str(old["model_fingerprint"]) != fingerprint:
                sys.exit(f"{args.native} was made on another model grid or sea mask "
                         f"({str(old['model_fingerprint'])[:12]}, now {fingerprint[:12]})")
        elif str(old["grid_sha256"]) != grid_sha:  # a file from before model_fingerprint
            sys.exit(f"{args.native} has no model_fingerprint and its grid_sha256 is not the live "
                     f"grid's ({str(old['grid_sha256'])[:12]}, now {grid_sha[:12]})")
        grid_sha = str(old["grid_sha256"])  # the grid the mean was made on
        mean_mm, hours = old["mean_mm"], int(old["hours"])
        start, end = str(old["start"]), str(old["end"])
    else:
        s, e = (datetime.fromisoformat(x) for x in (args.start, args.end))
        if s.tzinfo or e.tzinfo:
            ap.error("give --start and --end as UTC dates (YYYY-MM-DD), without a time zone")
        s, e = s.replace(tzinfo=timezone.utc), e.replace(tzinfo=timezone.utc)
        mean_mm, hours = native_mean(ds, s, e, args.checkpoint, fingerprint)
        start, end = s.isoformat(), e.isoformat()
    sea = model_wet(ds)
    # judged on the model's sea cells, as generate_norkyst_gribs judges them
    # (with --native the old file has them as no value already)
    stuck = stuck_in_samples(ds, sea, datetime.fromisoformat(start), datetime.fromisoformat(end))
    mean_mm = np.where(stuck, NODATA_MM, mean_mm).astype(np.int16)
    print(f"{int(stuck.sum())} stuck cells left out", file=sys.stderr)
    lat = np.ma.filled(ds["lat"][:], np.nan).astype(np.float64)
    lon = np.ma.filled(ds["lon"][:], np.nan).astype(np.float64)
    np.savez_compressed(
        args.out, mean_mm=mean_mm, grid_sha256=np.array(grid_sha),
        model_fingerprint=np.array(fingerprint), start=np.array(start),
        end=np.array(end), hours=np.array(hours), dataset=np.array(DATASET_URL),
        stuck_cells=np.array(int(stuck.sum())),
        **region_means(mean_mm, lat, lon, sea, stuck))
    print(f"-> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
