#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Offsets of CMEMS BAL `sla` from BSCD2000 at the In Situ BAL tide gauges, for
the BSCD2000 separation grids (#52): writes bal_datum_offsets.json, which
generate_datum_separation.py spreads by inverse distance over each BAL region
(GAUGE_OFFSETS, no base surface):

    level_bscd2000 = sla + separation

BAL `sla` is the height above the model's geoid; the gauges report on the
Baltic Sea Chart Datum 2000 (`BSCD2000(RH2000)`, `(N2000)`, `(EH2000)`, ...).
The difference is a smooth field (land uplift since the 2000 epoch, the
model's mean slope), about -0.1 to +0.3 m, so gauges alone carry it. Uplift
keeps moving it (up to ~7 mm a year in the Bothnian Bay), so the table holds
for generate_datum_separation.OFFSETS_MAX_AGE_DAYS after its window, then
the build stops: refit it yearly.

Per gauge of the bal_* regions in gauges.json (use, on BSCD2000; a gauge in
two regions counts once), at its cell (validate_datum.Cmems on the pinned
dataset, the nearest cell with `sla` at MIN_VALID_FRACTION of the hours):
  months    per whole month of the window with at least MIN_COVERAGE of its
            hours matched: mean of (observed - sla);
  mean_m    the mean of those months;
  offset_m  the lowest of them.
A gauge needs MIN_MONTHS such months, December and January among them
(LOW_SEASON: nearly every gauge has its lowest month there, and a gauge
without them gave an offset 4-5 cm above its twin's).

Why the lowest month (decided 2026-12-25): the model's error has a season and
weather of its own. With the lowest month, the level at the gauge stays at or
below the observed monthly mean in every month of the window, so it reads
low by mean_m - offset_m on average; never more water than the gauges show
in a month like those of the window.

Leave-one-site-out: each gauge's offset predicted, by inverse distance as
the grid does, from the gauges more than SITE_KM away; a twin gauge on the
same site would only test the twin. Reported per gauge: `loo_m`, how far the
predicted offset lies above the gauge's own lowest month, which is the worst
monthly-mean bias at the gauge had it not been used. The run fails (exit 2)
if that exceeds validate_datum.BIAS_MAX anywhere, or a region keeps fewer
than validate_datum.MIN_GAUGES gauges.

Usage:
    python bal_datum_offsets.py --start YYYY-MM --months 12
        [--gauges gauges.json] [--cache DIR] [--out bal_datum_offsets.json]

Requires: numpy, numcodecs, netCDF4, and through its imports
(generate_datum_separation, validate_datum) eccodes and xarray.
"""

import argparse
import json
import os
import sys
import traceback
from datetime import datetime, timezone

import numpy as np

import gauge_obs
import validate_datum as vd
from generate_datum_separation import CMEMS_WL, idw, local_xy

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE_ID = "cmems_bal"
REGION_PREFIX = "bal_"
DEFAULT_OUT = os.path.join(HERE, "bal_datum_offsets.json")
MIN_COVERAGE = 0.6  # of a month's hours, as validate_datum.MIN_COVERAGE of the window
MIN_MONTHS = 9      # three seasons at least
LOW_SEASON = ("12", "01")  # months a gauge must have: nearly every gauge has its lowest month in them
SITE_KM = 2.0       # leave-one-out leaves out the whole site (twin gauges within this distance)


def month_starts(first, n):
    y, m = first.year, first.month
    out = []
    for _ in range(n + 1):
        out.append(datetime(y, m, 1, tzinfo=timezone.utc))
        y, m = (y + 1, 1) if m == 12 else (y, m + 1)
    return out


def monthly_means(t, d, edges):
    """[(YYYY-MM, mean, hours)] of d per month with enough matched hours."""
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        k = (t >= a.timestamp()) & (t < b.timestamp())
        hours = (b - a).total_seconds() / 3600
        if k.sum() >= MIN_COVERAGE * hours:
            out.append((f"{a:%Y-%m}", float(d[k].mean()), int(k.sum())))
    return out


def gauge_row(model, grid, gauge, edges, cache):
    ms = model.series(gauge, grid, edges[0], edges[-1])
    if ms is None:
        return None, "no model cell with sla near the gauge"
    to, vo, datums = gauge_obs.observations(gauge, edges[0], edges[-1], cache)
    if datums and not all(gauge_obs.is_bscd2000(x) for x in datums):
        return None, f"observations on {sorted(datums)}, not BSCD2000"
    changed = vd.datum_mismatch(gauge, datums)
    if changed:
        return None, changed
    t, m, o = vd.match(ms["t"], ms["v"], to, vo)
    months = monthly_means(t, o - m, edges)
    if len(months) < MIN_MONTHS:
        return None, f"{len(months)} months with {MIN_COVERAGE:.0%} of their hours, need {MIN_MONTHS}"
    missing = [m for m in LOW_SEASON if not any(k.endswith("-" + m) for k, _, _ in months)]
    if missing:
        return None, f"no month {', '.join(missing)} (the low season), so its lowest month may be too high"
    means = [x[1] for x in months]
    return {"id": gauge["id"], "platform": gauge["platform"], "lat": gauge["lat"], "lon": gauge["lon"],
            "datum": gauge["datum"], "cell": [round(ms["lat"], 5), round(ms["lon"], 5)],
            "km": round(ms["km"], 2), "n": int(t.size),
            "months": {k: round(v, 3) for k, v, _ in months},
            "mean_m": round(float(np.mean(means)), 3), "offset_m": round(float(min(means)), 3)}, None


def leave_one_out(rows):
    """Per gauge: its offset predicted from the gauges of other sites (more
    than SITE_KM away) and how far that lies above its own lowest month (the
    worst monthly-mean bias there)."""
    out = []
    for r in rows:
        x, y = local_xy([g["lat"] for g in rows], [g["lon"] for g in rows], r["lat"])
        qx, qy = local_xy([r["lat"]], [r["lon"]], r["lat"])
        far = np.hypot(np.asarray(x) - qx[0], np.asarray(y) - qy[0]) > SITE_KM * 1000
        if not far.any():
            raise ValueError(f"{r['id']}: no gauge of another site to check it against")
        o = float(idw(x[far], y[far], [g["offset_m"] for g, f in zip(rows, far) if f], qx, qy)[0])
        out.append({"id": r["id"], "offset_loo_m": round(o, 3), "loo_m": round(o - r["offset_m"], 3),
                    "loo_mean_m": round(o - r["mean_m"], 3)})
    return out


def gauges_of(regions):
    """Usable gauges of the bal_* regions, each platform once, and the regions
    each one is in."""
    seen, member = {}, {}
    for rid, gs in sorted(regions.items()):
        if not rid.startswith(REGION_PREFIX):
            continue
        for g in gs:
            if not g.get("use", True):
                continue
            seen.setdefault(g["platform"], g)
            member.setdefault(g["platform"], []).append(rid)
    return list(seen.values()), member


def main():
    p = argparse.ArgumentParser(description=__doc__.strip().split("\n\n")[0])
    p.add_argument("--start", required=True, help="first month of the window, YYYY-MM")
    p.add_argument("--months", type=int, default=12)
    p.add_argument("--gauges", default=vd.DEFAULT_GAUGES)
    p.add_argument("--cache", default="/tmp/validate_datum/cache")
    p.add_argument("--out", default=DEFAULT_OUT)
    a = p.parse_args()
    edges = month_starts(datetime.strptime(a.start, "%Y-%m").replace(tzinfo=timezone.utc), a.months)
    with open(a.gauges) as f:
        regions = json.load(f)["regions"]
    gauges, member = gauges_of(regions)
    bal_regions = {rid for rid in regions if rid.startswith(REGION_PREFIX)}  # a region with no usable gauge too
    model = vd.Cmems(SOURCE_ID)
    # Separation 0 at every model node: series() then gives sla at the gauge's cell.
    grid = (model.lat, model.lon, np.zeros((model.lat.size, model.lon.size)))
    pin = CMEMS_WL[SOURCE_ID]
    doc = {"comment": "Offsets of CMEMS BAL sla from BSCD2000 at In Situ BAL tide gauges; made by "
                      "bal_datum_offsets.py, used by generate_datum_separation.py (#52).",
           "window": {"start": edges[0].isoformat(), "end": edges[-1].isoformat(),
                      "model": f"{pin['water_level']}_{pin['version']} {pin['variable']}, ARCO",
                      "observations": "CMEMS In Situ TAC BAL (INSITU_BAL_PHYBGCWAV_DISCRETE_MYNRT_013_032)"},
           "offset": "offset_m = lowest monthly mean of (observed - sla)",
           "gauges": [], "skipped": []}
    for g in gauges:
        try:
            row, why = gauge_row(model, grid, g, edges, a.cache)
        except (OSError, ValueError) as e:  # a download or answer failing: skip the gauge, say why
            traceback.print_exc()
            row, why = None, f"{type(e).__name__}: {e}"
        if row is None:
            doc["skipped"].append({"id": g["id"], "platform": g["platform"], "reason": why})
            print(f"  {g['id']}: skipped, {why}", file=sys.stderr)
            continue
        row["regions"] = member[g["platform"]]
        doc["gauges"].append(row)
        print(f"  {g['id']}: mean {row['mean_m']:+.3f} offset {row['offset_m']:+.3f} "
              f"months {len(row['months'])}", file=sys.stderr)
    doc["gauges"].sort(key=lambda r: (r["lat"], r["lon"]))
    loo = leave_one_out(doc["gauges"]) if len(doc["gauges"]) >= 3 else []
    doc["leave_one_out"] = loo
    bad = [x for x in loo if x["loo_m"] > vd.BIAS_MAX]
    for x in bad:
        print(f"  {x['id']}: {x['loo_m']:+.3f} m too much water without its own offset", file=sys.stderr)
    per_region = {}
    for r in doc["gauges"]:
        for rid in r["regions"]:
            per_region[rid] = per_region.get(rid, 0) + 1
    few = sorted(rid for rid in bal_regions if per_region.get(rid, 0) < vd.MIN_GAUGES)
    for rid in few:
        print(f"  {rid}: {per_region.get(rid, 0)} gauges with an offset, need {vd.MIN_GAUGES}", file=sys.stderr)
    failed = bool(bad or few)
    out = a.out + ".failed" if failed else a.out  # never overwrite the table with one that fails
    with open(out, "w") as f:
        json.dump(doc, f, indent=1)
        f.write("\n")
    if failed:
        print(f"  not used, written to {out}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
