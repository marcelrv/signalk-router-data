#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Offsets of RWS DCSM-FM `sep` from NAP at the RWS gauges, for the DCSM LAT
separation grids (#53): writes dcsm_datum_offsets.json, which
generate_datum_separation.py spreads by inverse distance and adds to
NAP-LAT (NLGEO2018 - NLLAT2018).

Per gauge of dcsm_wadden / dcsm_delta in gauges.json (use, and not
"offset": false, which marks a gauge for validate_datum.py only, with
"offset_reason"):
  bias       mean of (sep - measured level above NAP) over the window, at the
             gauge's open-water cell (validate_datum.Dcsm, the collector
             archive: 00Z runs, leads 0-23 h);
  sa_window  RWS's seasonal term SA (scripts/DCSM-FM/rws_tide.json, the table
             the DCSM height grids use, else the gauge's own "sa" in
             gauges.json) averaged over the same hours;
  sa_amp     its amplitude;
  offset     -bias - (sa_window + sa_amp).

Why the margin (decided 2026-12-24, #53): the window is short and in
November-December the water stands at its seasonal high. If the model has
the seasonal cycle, -bias alone is right all year; if it does not, a winter
-bias puts sa_window + sa_amp (0.12-0.22 m) too much water near the seasonal
low in spring. With the margin the level stays below the water at the gauges in
either case (between them within validate_datum.BIAS_MAX, see the
leave-one-out below): in winter it leaves out sa_window + sa_amp, at the seasonal low it
reads right if the model lacks the season. A second window (February) tells
which case holds; the margin can then go.

Leave-one-gauge-out: each gauge's offset predicted from the others (inverse
distance, as the grid does). Reported per gauge: the bias left there in the
window, and the worst bias over the year if the model lacks the season
(window bias + seasonal swing); the run fails (exit 2) if that exceeds
validate_datum.BIAS_MAX anywhere. The season is SA only: rws_tide.json has
no SSA, whose few centimetres the BIAS_MAX headroom (worst +0.05 m) covers.

Usage:
    python dcsm_datum_offsets.py --dcsm-archive DIR --end YYYY-MM-DD [--days 48]
        [--gauges gauges.json] [--cache DIR] [--out dcsm_datum_offsets.json]

Requires: numpy, netCDF4, and through its imports (generate_datum_separation, validate_datum) eccodes, xarray and scipy.
"""

import argparse
import json
import os
import sys
from datetime import datetime, timedelta, timezone

import numpy as np

import gauge_obs
import validate_datum as vd
from generate_datum_separation import idw, local_xy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "DCSM-FM"))
from dcsm_to_utcef import design_matrix  # noqa: E402
sys.path.insert(0, os.path.join(HERE, "sources"))
import rws_dcsm  # noqa: E402

REGIONS = ("dcsm_wadden", "dcsm_delta")
RWS_TIDE = os.path.join(HERE, "..", "DCSM-FM", "rws_tide.json")
DEFAULT_OUT = os.path.join(HERE, "dcsm_datum_offsets.json")
# Dummy separation grid for Dcsm.series: 0 at every node of the region's box.
GRID_STEP = 0.0025


def sa_series(minutes, amp, phase_deg):
    """RWS's SA term (m) at `minutes` since the epoch, the convention of
    dcsm_to_utcef.design_matrix (A cos(V0 - g), f = 1, u = 0)."""
    X = design_matrix(np.asarray(minutes, float), ["SA"], {}, {})
    g = np.radians(phase_deg)
    return amp * (np.cos(g) * X[:, 1] + np.sin(g) * X[:, 2])


def gauge_row(model, gauge, tide, start, end, cache):
    b = rws_dcsm.REGIONS[model["rid"]]["bounds"]
    lats = np.arange(b["min_lat"], b["max_lat"] + GRID_STEP / 2, GRID_STEP)
    lons = np.arange(b["min_lon"], b["max_lon"] + GRID_STEP / 2, GRID_STEP)
    ms = model["reader"].series(gauge, (lats, lons, np.zeros((lats.size, lons.size))), start, end)
    if ms is None:
        return None, "no open-water model cell near the gauge"
    to, vo, datums = gauge_obs.observations(dict(gauge, to_chart_datum_m=0.0), start, end, cache)
    if datums and datums != {"NAP"}:
        return None, f"observations on {sorted(datums)}, not NAP"
    t, m, o = vd.match(ms["t"], ms["v"], to, vo)
    hours = (end - start).total_seconds() / 3600
    if t.size < vd.MIN_COVERAGE * hours:
        return None, f"{t.size} matched hours of {hours:.0f}"
    amp, phase = tide["constituents"]["SA"]
    sa_w = float(np.mean(sa_series(t / 60.0, amp, phase)))
    bias = float(np.mean(m - o))
    return {"id": gauge["id"], "lat": gauge["lat"], "lon": gauge["lon"],
            "cell": [round(ms["lat"], 5), round(ms["lon"], 5)], "km": round(ms["km"], 2), "n": int(t.size),
            "bias_m": round(bias, 3), "sa_window_m": round(sa_w, 3), "sa_amp_m": round(float(amp), 3),
            "offset_m": round(-bias - sa_w - float(amp), 3)}, None


def gauge_tide(gauge, tide):
    """The gauge's RWS tide constants: rws_tide.json (also used for the DCSM
    heights), else the SA term in the gauges.json entry ("sa": [amplitude m,
    phase deg], fitted the same way by rws_gauges.constants)."""
    if gauge["code"] in tide:
        return tide[gauge["code"]]
    if "sa" in gauge:
        return {"constituents": {"SA": gauge["sa"]}}
    raise KeyError(f"{gauge['code']}: no SA term in rws_tide.json or gauges.json")


def leave_one_out(rows):
    """Per gauge: offset from the others, bias left in the window, and the
    worst bias over the year if the model lacks the season."""
    lat0 = float(np.mean([r["lat"] for r in rows]))
    x, y = local_xy([r["lat"] for r in rows], [r["lon"] for r in rows], lat0)
    off = np.array([r["offset_m"] for r in rows])
    out = []
    for n, r in enumerate(rows):
        k = np.arange(len(rows)) != n
        o = float(idw(x[k], y[k], off[k], [x[n]], [y[n]])[0])
        left = r["bias_m"] + o
        out.append({"id": r["id"], "offset_loo_m": round(o, 3), "bias_window_m": round(left, 3),
                    "worst_no_season_m": round(left + r["sa_window_m"] + r["sa_amp_m"], 3)})
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.strip().split("\n\n")[0])
    p.add_argument("--dcsm-archive", required=True)
    p.add_argument("--end", required=True, help="first day after the window (UTC), YYYY-MM-DD")
    p.add_argument("--days", type=int, default=48)
    p.add_argument("--gauges", default=vd.DEFAULT_GAUGES)
    p.add_argument("--cache", default="/tmp/validate_datum/cache")
    p.add_argument("--out", default=DEFAULT_OUT)
    a = p.parse_args()
    end = datetime.strptime(a.end, "%Y-%m-%d").replace(tzinfo=timezone.utc)
    start = end - timedelta(days=a.days)
    with open(a.gauges) as f:
        gauges = json.load(f)["regions"]
    with open(RWS_TIDE) as f:
        tide = json.load(f)["gauges"]
    reader = vd.Dcsm(a.dcsm_archive)
    doc = {"comment": "Offsets of DCSM-FM sep from NAP at RWS gauges, with a seasonal margin; "
                      "made by dcsm_datum_offsets.py, used by generate_datum_separation.py (#53).",
           "window": {"start": start.isoformat(), "end": end.isoformat(),
                      "model": "matroos-collector archive, 00Z runs, leads 0-23 h",
                      "observations": "RWS ddapi20 WATHTE NAP meting, quality code 00"},
           "offset": "offset_m = -bias_m - (sa_window_m + sa_amp_m)",
           "regions": {}}
    worst = []
    for rid in REGIONS:
        rows, skipped = [], []
        for g in gauges.get(rid, []):
            if not g.get("use", True):
                continue
            if g.get("offset") is False:  # validation only (validate_datum.py)
                skipped.append({"id": g["id"], "reason": "validation only: " + g.get("offset_reason", "")})
                continue
            try:
                row, why = gauge_row({"rid": rid, "reader": reader}, g, gauge_tide(g, tide), start, end, a.cache)
            except (OSError, ValueError) as e:  # a download or answer failing: skip the gauge, say why
                row, why = None, f"{type(e).__name__}: {e}"
            if row is None:
                skipped.append({"id": g["id"], "reason": why})
                print(f"  {rid} {g['id']}: skipped, {why}", file=sys.stderr)
                continue
            rows.append(row)
            print(f"  {rid} {g['id']}: bias {row['bias_m']:+.3f} SA {row['sa_window_m']:+.3f} "
                  f"amp {row['sa_amp_m']:.3f} offset {row['offset_m']:+.3f}", file=sys.stderr)
        loo = leave_one_out(rows) if len(rows) >= 3 else []
        doc["regions"][rid] = {"gauges": rows, "skipped": skipped, "leave_one_out": loo}
        worst += [(rid, x["id"], x["worst_no_season_m"]) for x in loo]
    bad = [w for w in worst if w[2] > vd.BIAS_MAX]
    for rid, gid, w in bad:
        print(f"  {rid} {gid}: up to {w:+.3f} m too much water without the season", file=sys.stderr)
    failed = bad or any(len(r["gauges"]) < vd.MIN_GAUGES for r in doc["regions"].values())
    out = a.out + ".failed" if failed else a.out  # never overwrite the table with one that fails
    with open(out, "w") as f:
        json.dump(doc, f, indent=1)
        f.write("\n")
    if failed:
        print(f"  not used, written to {out}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
