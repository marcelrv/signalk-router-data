#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""Keep a daily archive of the CIOPS sea surface height (sossheig, #54).

A chart-datum separation for CIOPS needs the model's own mean level over a
long window, and the MSC Datamart keeps only 30 days (HPFX about 50). This
script stores, per CIOPS domain and day, the mean of the 24 hourly fields and
the hourly values at the tide-gauge cells of ciops_archive_gauges.json, in one
file per domain and month:

  ciops_ssh_<domain>_<YYYYMM>.npz
    days        (D,)       YYYYMMDD
    mean_mm     (D, nj, ni) int16, mm; NODATA_MM where a cell is not wet at
                           every hour of the day
    hours       (D,)       number of hourly fields in the day's mean
    times       (D, 24)    valid time (s since 1970, UTC), NaN when missing
    versions    (D, 24)    product_version of each file ("" when missing)
    gauge       (D, 24, G) float32 m at the gauge cells, NaN when missing
    lat, lon    axes of the domain grid (lon in -180..180)
    gauge_codes (G,), gauge_cells (G, 2) as (j, i)
    since       (only in a month started with --since) first day the month takes

A "day" is the leads 1-6 of the 00/06/12/18 UTC runs of that date (valid
01:00 to 24:00 UTC), the freshest forecast for every hour.

Usage:
  python ciops_ssh_archive.py BUNDLE_DIR [--days 25] [--released NAMES] [--base URL] [--now ISO]
                              [--since YYYYMMDD] [--deadline-minutes M]

BUNDLE_DIR holds the bundles already on the release (the workflow downloads
the current and the previous month's); days missing from them, of the last
--days complete days, are fetched and added. A bundle named in NAMES (the
release's assets) but not in BUNDLE_DIR stops that month rather than start it
afresh. A day with fewer than 24 files waits for a later run until it is
PARTIAL_AFTER_DAYS old (`final`); then it is stored with the files there are,
leaving out any that cannot be read, are at the wrong valid time or on
another grid. A day with no file fails the run until it is final, and is then
left out (the bundle has no row for it). Each bundle written is named on
stdout (a name may repeat); the exit code is 1 if any day failed.
If ECCC changes a domain's grid within a month, the rest of that month fails
("on another grid"). Then rename that month's bundle on the release (e.g. to
..._<YYYYMM>a.npz), run this script once by hand with --since <first day on
the new grid> into an empty directory and upload the bundle it writes; the
daily runs carry on from it. Disable the workflow while doing so, and wait
for any run already going to end (disabling does not stop it), so no
scheduled run can upload over the new bundle. Stdlib, numpy and netCDF4.
"""

import argparse
import http.client
import io
import json
import os
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone

import netCDF4
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "sources"))
import eccc_ciops  # noqa: E402

GAUGES = os.path.join(HERE, "ciops_archive_gauges.json")
NODATA_MM = -32768
RUNS = ("00", "06", "12", "18")
LEADS = range(1, 7)
HOURS_PER_DAY = len(RUNS) * len(LEADS)
# A day's last run (18 UTC) is complete on the Datamart about 7 h 10 min
# after its run time; it is fetched from 03:00 UTC the next day on.
READY_AFTER = timedelta(hours=27)
FILL_GUARD_M = 100.0  # an unmasked fill value (1e20), as generate_ciops_gribs.py
USER_AGENT = "signalk-router-data-ciops-archive/1.0"
HTTP_TIMEOUT = 120
WORKERS = 6
# A day with fewer than 24 hourly files is left for a later run while the
# Datamart (30 days) may still complete it; from this age on it is stored as
# it is (`hours` says how many).
PARTIAL_AFTER_DAYS = 20
# A gauge farther than this from its cell (degrees; the grid is 0.02-0.03 deg)
# is an error in ciops_archive_gauges.json or a gauge outside the model. The
# farthest listed one is Bedford Institute, 0.12 deg (Bedford Basin).
MAX_CELL_DEG = 0.15


class NoFiles(ValueError):
    """No file of the day is on the Datamart."""


def bundle_name(domain, month):
    return f"ciops_ssh_{domain}_{month}.npz"


def file_path(domain, day, run, lead):
    """Path of a SeaSfcHeight file below the Datamart (or HPFX) root."""
    d = eccc_ciops.DOMAINS[domain]
    return (f"{day}/WXO-DD/model_ciops/{d['path']}/{run}/{lead:03d}/"
            f"{eccc_ciops.wl_file_name(domain, day, run, lead)}")


def fetch(url, attempts=3, delay=10):
    """The file's bytes, None when it does not exist (404)."""
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for k in range(1, attempts + 1):
        try:
            with urllib.request.urlopen(req, timeout=HTTP_TIMEOUT) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
        except (urllib.error.URLError, OSError, http.client.HTTPException) as e:
            err = e
        if k < attempts:
            time.sleep(delay * k)
    raise err


def read_field(raw):
    """(lat, lon, sossheig m with NaN where missing, valid time s, product_version)."""
    ds = netCDF4.Dataset("inmemory.nc", memory=raw)
    try:
        ds.set_auto_mask(True)
        lat = np.asarray(np.ma.getdata(ds["latitude"][:]), dtype=np.float64)
        lon = np.asarray(np.ma.getdata(ds["longitude"][:]), dtype=np.float64)
        v = ds["sossheig"]
        a = np.ma.filled((v[0] if v.ndim == 3 else v[0, 0]).astype(np.float64), np.nan)
        tv = ds["time"]
        t = netCDF4.num2date(tv[0], tv.units, only_use_cftime_datetimes=False)
        t = t.replace(tzinfo=timezone.utc).timestamp()
        version = str(getattr(ds, "product_version", ""))
    finally:
        ds.close()
    a[~np.isfinite(a) | (np.abs(a) > FILL_GUARD_M)] = np.nan
    return lat, np.where(lon > 180, lon - 360, lon), a, float(t), version


def gauge_cells(lat, lon, wet, gauges):
    """(j, i) of the wet cell nearest each gauge; `wet` is the mask of cells wet
    at every hour of a day, so a gauge does not land on a drying cell."""
    jj, ii = np.nonzero(wet)
    if not len(jj):
        raise ValueError("no cell is wet at every hour")
    cells = []
    for g in gauges:
        dx = (lon[ii] - g["lon"]) * np.cos(np.radians(g["lat"]))
        dy = lat[jj] - g["lat"]
        d2 = dx * dx + dy * dy
        k = int(np.argmin(d2))
        if d2[k] > MAX_CELL_DEG ** 2:
            raise ValueError(f"gauge {g['code']} is {np.sqrt(d2[k]):.2f} deg from the nearest wet cell")
        cells.append((int(jj[k]), int(ii[k])))
    return np.array(cells, dtype=np.int32).reshape(-1, 2)


def wet_every_hour(fields):
    """Mask of the cells wet in every field present."""
    have = [f for f in fields if f is not None]
    shapes = {f[2].shape for f in have}
    if len(shapes) != 1:
        raise ValueError(f"fields of different shapes in one day: {sorted(shapes)}")
    wet = np.ones(have[0][2].shape, dtype=bool)
    for f in have:
        wet &= np.isfinite(f[2])
    return wet


def slot_time(day, k):
    """Valid time (s) of slot k of `day`: lead k % 6 + 1 of run k // 6."""
    t0 = datetime.strptime(day, "%Y%m%d").replace(tzinfo=timezone.utc)
    return (t0 + timedelta(hours=int(RUNS[k // len(LEADS)]) + LEADS[k % len(LEADS)])).timestamp()


def same_grid(grid, lat, lon):
    return (grid[0].shape == lat.shape and grid[1].shape == lon.shape
            and np.allclose(grid[0], lat, rtol=0, atol=1e-6) and np.allclose(grid[1], lon, rtol=0, atol=1e-6))


def day_record(fields, cells, day=None):
    """One day from its hourly fields [(lat, lon, a, t, version) or None];
    with `day`, each field's valid time must be that of its slot."""
    have = [f for f in fields if f is not None]
    if day is not None:
        for k, f in enumerate(fields):
            if f is not None and abs(f[3] - slot_time(day, k)) > 1.0:
                raise ValueError(f"slot {k} of {day} is valid at "
                                 f"{datetime.fromtimestamp(f[3], timezone.utc):%Y-%m-%dT%H:%MZ}")
    times = np.full(HOURS_PER_DAY, np.nan)
    versions = np.full(HOURS_PER_DAY, "", dtype="<U64")
    gauge = np.full((HOURS_PER_DAY, len(cells)), np.nan, dtype=np.float32)
    wet = wet_every_hour(fields)
    shape = wet.shape
    acc = np.zeros(shape)
    for k, f in enumerate(fields):
        if f is None:
            continue
        _, _, a, t, ver = f
        times[k], versions[k] = t, ver
        if len(cells):
            gauge[k] = a[cells[:, 0], cells[:, 1]]
        acc[wet] += a[wet]
    mean = np.full(shape, NODATA_MM, dtype=np.int16)
    mean[wet] = np.clip(np.rint(acc[wet] / len(have) * 1000.0), -32767, 32767).astype(np.int16)
    return {"mean_mm": mean, "hours": len(have), "times": times, "versions": versions, "gauge": gauge}


def load_bundle(path):
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


def add_day(bundle, day, rec, lat, lon, codes, cells):
    """Bundle with `day` added (days kept in order); a new bundle when None."""
    if bundle is None:
        bundle = {"days": np.zeros(0, dtype="<U8"),
                  "mean_mm": np.zeros((0,) + rec["mean_mm"].shape, dtype=np.int16),
                  "hours": np.zeros(0, dtype=np.uint8),
                  "times": np.zeros((0, HOURS_PER_DAY)),
                  "versions": np.zeros((0, HOURS_PER_DAY), dtype="<U64"),
                  "gauge": np.zeros((0, HOURS_PER_DAY, len(codes)), dtype=np.float32),
                  "lat": lat, "lon": lon, "gauge_codes": np.array(codes, dtype="<U16"),
                  "gauge_cells": cells}
    if not same_grid((bundle["lat"], bundle["lon"]), lat, lon):
        raise ValueError(f"{day}: the domain grid changed within the month; start a new bundle by hand")
    if day in set(bundle["days"].tolist()):
        raise ValueError(f"{day} is already in the bundle")
    days = np.append(bundle["days"], day)
    order = np.argsort(days, kind="stable")
    out = dict(bundle)
    out["days"] = days[order]
    for key, value in (("mean_mm", rec["mean_mm"]), ("hours", rec["hours"]), ("times", rec["times"]),
                       ("versions", rec["versions"]), ("gauge", rec["gauge"])):
        out[key] = np.concatenate([bundle[key], np.asarray(value, dtype=bundle[key].dtype)[None]])[order]
    return out


def save_bundle(path, bundle):
    buf = io.BytesIO()
    np.savez_compressed(buf, **bundle)
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        f.write(buf.getvalue())
    os.replace(tmp, path)


def days_to_do(now, n_days):
    """The last n_days complete days (YYYYMMDD), oldest first."""
    last = (now - READY_AFTER).date()
    return [(last - timedelta(days=k)).strftime("%Y%m%d") for k in range(n_days - 1, -1, -1)]


def archive_day(domain, day, bundle, base, gauges, final, last=False):
    """The bundle with `day` added, or None when the day is left for a later
    run (incomplete and not `final`). Once `final`, a file that is not there
    (404) or cannot be read, is at the wrong valid time or on another grid
    counts as missing; a download error does so only when the day is also on
    its `last` run in the window, and fails the day before that.
    Raises NoFiles when no file of the day exists (all 404)."""
    items = [(r, lead) for r in RUNS for lead in LEADS]
    errors = []

    def get(it):
        try:
            return fetch(f"{base}/{file_path(domain, day, *it)}")
        except Exception as e:  # noqa: BLE001 - after fetch's retries
            if not (final and last):
                raise
            errors.append(it)
            print(f"{domain} {day}: {it[0]}Z+{it[1]} left out ({type(e).__name__}: {e})", file=sys.stderr)
            return None

    with ThreadPoolExecutor(WORKERS) as ex:
        raws = list(ex.map(get, items))
    n = sum(r is not None for r in raws)
    if n == 0:
        if errors:
            raise ValueError(f"no file could be downloaded ({len(errors)} errors)")
        raise NoFiles("no files (Datamart path or names changed?)")
    if n < HOURS_PER_DAY and not final:
        print(f"{domain} {day}: {n}/{HOURS_PER_DAY} hours, left for a later run", file=sys.stderr)
        return None
    fields = []
    grid = (bundle["lat"], bundle["lon"]) if bundle is not None else None
    for k, r in enumerate(raws):
        f = None
        if r is not None:
            try:
                f = read_field(r)
                if abs(f[3] - slot_time(day, k)) > 1.0:
                    raise ValueError(f"slot {k} of {day} is valid at "
                                     f"{datetime.fromtimestamp(f[3], timezone.utc):%Y-%m-%dT%H:%MZ}")
                if f[2].shape != (f[0].size, f[1].size):
                    raise ValueError(f"slot {k} of {day}: field {f[2].shape} does not fit its axes")
                if np.nanmax(np.abs(f[2]), initial=0.0) > 32.767:
                    raise ValueError(f"slot {k} of {day}: sossheig beyond the int16 mm range (32.767 m)")
                if grid is None:
                    grid = f[0], f[1]
                if not same_grid(grid, f[0], f[1]):
                    raise ValueError(f"slot {k} of {day} is on another grid")
            except Exception as e:  # noqa: BLE001 - a bad file: the day waits, or goes without it
                if not final:
                    raise
                print(f"{domain} {day}: slot {k} left out ({type(e).__name__}: {e})", file=sys.stderr)
                f = None
        fields.append(f)
    if not any(f is not None for f in fields):
        raise ValueError("no readable file")
    lat, lon = next(f for f in fields if f is not None)[:2]
    if bundle is not None:
        codes, cells = bundle["gauge_codes"].tolist(), bundle["gauge_cells"]
    else:
        codes = [g["code"] for g in gauges]
        cells = gauge_cells(lat, lon, wet_every_hour(fields), gauges)
    rec = day_record(fields, cells, day)
    out = add_day(bundle, day, rec, lat, lon, codes, cells)
    print(f"{domain} {day}: {rec['hours']}/{HOURS_PER_DAY} hours, "
          f"versions {sorted(set(rec['versions'].tolist()) - {''})}", file=sys.stderr)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("bundle_dir")
    ap.add_argument("--days", type=int, default=25,
                    help="how many past complete days to fill in (the Datamart keeps 30)")
    ap.add_argument("--released", help="file with the names of the assets already on the release: "
                    "a bundle listed there but not in BUNDLE_DIR is never started afresh")
    ap.add_argument("--base", default=eccc_ciops.DATAMART_BASE,
                    help="Datamart root (https://hpfx.collab.science.gc.ca for a backfill)")
    ap.add_argument("--now", help="ISO time to count back from (default: now)")
    ap.add_argument("--since", help="YYYYMMDD: skip earlier days (to start a month afresh after a grid change)")
    ap.add_argument("--deadline-minutes", type=float,
                    help="start no new day after this long (the rest waits for the next run; exit 1)")
    a = ap.parse_args(argv)
    t_start = time.monotonic()
    now = datetime.fromisoformat(a.now) if a.now else datetime.now(timezone.utc)
    now = now.replace(tzinfo=timezone.utc) if now.tzinfo is None else now.astimezone(timezone.utc)
    released = set()
    if a.released:
        with open(a.released, encoding="utf-8") as f:
            names = {line.strip() for line in f if line.strip()}
        # A NAME.replaced or NAME.uploading (release_upload.py, interrupted)
        # stands for a NAME that is on the release too.
        released = {n.removesuffix(".replaced").removesuffix(".uploading") for n in names}
    with open(GAUGES, encoding="utf-8") as f:
        gauge_list = json.load(f)["domains"]
    os.makedirs(a.bundle_dir, exist_ok=True)
    days = [d for d in days_to_do(now, a.days) if not a.since or d >= a.since]
    last_day = (now - READY_AFTER).date()
    failed = []
    bundles = {}  # (domain, month) -> bundle or None
    # Day by day across the domains, so a slow domain does not use up the
    # time of the others.
    for day in days:
        for domain in eccc_ciops.DOMAINS:
            if a.deadline_minutes is not None and time.monotonic() - t_start > a.deadline_minutes * 60:
                failed.append(f"deadline of {a.deadline_minutes:g} min reached at {domain} {day}; "
                              "the rest waits for the next run")
                print(f"failed: {failed[-1]}", file=sys.stderr)
                return 1
            month = day[:6]
            name = bundle_name(domain, month)
            path = os.path.join(a.bundle_dir, name)
            try:
                if (domain, month) not in bundles:
                    if os.path.exists(path):
                        bundles[domain, month] = load_bundle(path)
                    elif name in released:
                        raise ValueError(f"{name} is on the release but not in {a.bundle_dir}")
                    else:
                        bundles[domain, month] = None
                b = bundles[domain, month]
                if b is not None and (day in set(b["days"].tolist())
                                      or ("since" in b and day < str(b["since"]))):
                    continue
                age = (last_day - datetime.strptime(day, "%Y%m%d").date()).days
                final = age >= PARTIAL_AFTER_DAYS
                try:
                    new = archive_day(domain, day, b, a.base, gauge_list.get(domain, []), final,
                                      last=day == days[0] and age >= a.days - 1)
                except NoFiles:
                    if final or day == days[-1]:
                        # final: lost upstream, left out (the run stays green after
                        # 20 days of failing); newest: not published yet
                        print(f"{domain} {day}: no files{', left out' if final else ' yet'}", file=sys.stderr)
                        continue
                    raise
                if new is None:
                    continue
                if b is None and a.since and a.since[:6] == month:
                    new["since"] = np.array(a.since)  # kept: later runs skip the days before it
                save_bundle(path, new)
                bundles[domain, month] = new
                print(name, flush=True)  # changed: uploaded even if a later day fails
            except Exception as e:  # noqa: BLE001 - reported; the other days and domains still run
                failed.append(f"{domain} {day}: {type(e).__name__}: {e}")
                print(f"failed: {failed[-1]}", file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
