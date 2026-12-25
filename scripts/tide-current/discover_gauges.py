#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Draft gauges.json for validate_datum.py: the tide gauges inside each region
of datum_separation.json, with their datum.

  - CMEMS In Situ TAC (BAL, IBI, MED, NWS): tide gauges (`/TG/`) with SLEV in
    the month given, inside the region's bounds. Each one's datum is read from
    one of its files (`SLEV.sea_level_datum`); a gauge on a datum that is not
    the chart datum of the region's grid (LAT regions: the national chart
    datums; BSCD2000 regions: BSCD2000 in any realisation) gets use = false
    until its offset is known.
  - Shom REFMAR (New Caledonia): stations inside the bounds; state OLD
    (stopped) gets use = false. Heights are above the hydrographic zero.

A gauge already in the existing file keeps its hand-edited fields
(HAND_KEYS: use, reason, to_chart_datum_m, accept_low, accept_low_max_m,
accept_low_offset_m, max_km), so hand
edits survive a rerun.

Usage:
    python discover_gauges.py [--month YYYYMM] [--out gauges.json] [--cache DIR]

Requires: numpy, netCDF4.
"""

import argparse
import json
import os
import sys
from datetime import datetime, timedelta, timezone

import datum_separation
import gauge_obs

HERE = os.path.dirname(os.path.abspath(__file__))
# Region source -> where its gauges come from.
INSITU_FOR = {"cmems_bal": ("BAL",), "cmems_ibi": ("IBI", "NWS"), "cmems_med": ("MED",),
              "cmems_nws": ("NWS", "IBI")}
SHOM_FOR = {"noaa_stofs"}  # Shom gauges elsewhere (BayonneBoucau, the MED RONIM ports) are added by hand and kept
# Fields set by hand that a rerun keeps; the optional ones are dropped when
# the existing entry has none.
HAND_KEYS = ("use", "reason", "to_chart_datum_m", "accept_low", "accept_low_max_m",
             "accept_low_offset_m", "max_km")
OPTIONAL_HAND_KEYS = {"reason", "accept_low", "accept_low_max_m", "accept_low_offset_m", "max_km"}


def keep_hand_edits(g, prev):
    """Copy the hand-edited fields of the existing entry `prev` onto the
    freshly drafted entry `g`."""
    for k in HAND_KEYS:
        if k in prev:
            g[k] = prev[k]
        elif k in OPTIONAL_HAND_KEYS:
            g.pop(k, None)
    return g


def on_chart_datum(datum, to_datum):
    """True when an In Situ gauge's datum is the chart datum of a grid to `to_datum`."""
    if to_datum == "bscd2000":
        return gauge_obs.is_bscd2000(datum)
    return datum.strip().lower() in gauge_obs.CHART_DATUM_NAMES


def inside(b, lat, lon):
    return b["min_lat"] <= lat <= b["max_lat"] and b["min_lon"] <= lon <= b["max_lon"]


def insitu_candidates(products, month, cache):
    """platform -> (product, lat, lon, institution) of tide gauges with SLEV in month."""
    out = {}
    for product in products:
        for r in gauge_obs.insitu_index(product, "monthly", cache):
            f = r["file_name"]
            if "/TG/" not in f or f"/{month}/" not in f or "SLEV" not in r.get("parameters", ""):
                continue
            platform = f.rsplit("/", 1)[-1][:-len(f"_{month}.nc")]
            if platform in out:
                continue
            out[platform] = (product, float(r["geospatial_lat_min"]), float(r["geospatial_lon_min"]),
                             r["institution"], f)
    return out


def main():
    p = argparse.ArgumentParser()
    last = (datetime.now(timezone.utc).replace(day=1) - timedelta(days=1)).strftime("%Y%m")
    p.add_argument("--month", default=last)
    p.add_argument("--out", default=os.path.join(HERE, "gauges.json"))
    p.add_argument("--cache", default="/tmp/validate_datum/cache")
    a = p.parse_args()

    old, old_regions = {}, {}
    if os.path.exists(a.out):
        with open(a.out) as f:
            old_regions = json.load(f)["regions"]
        for rid, gs in old_regions.items():
            for g in gs:
                old[(rid, g["id"])] = g

    regions = {}
    insitu = {}
    shom = None
    datum_of = {}
    for grid in datum_separation.load()["grids"]:
        rid, b, src = grid["region_id"], grid["bounds"], grid["currents_source_id"]
        gauges = []
        if src in INSITU_FOR:
            key = INSITU_FOR[src]
            if key not in insitu:
                insitu[key] = insitu_candidates(key, a.month, a.cache)
            for platform, (product, lat, lon, inst, f) in sorted(insitu[key].items(), key=lambda kv: kv[1][1]):
                if not inside(b, lat, lon):
                    continue
                if platform not in datum_of:
                    data = gauge_obs._cached(f"{gauge_obs.insitu_base(product)}/{f}", a.cache,
                                             f"insitu/{product}/{os.path.basename(f)}")
                    datum_of[platform] = gauge_obs.read_insitu_file(data)[2]
                datum = datum_of[platform] or "unknown"
                cd = on_chart_datum(datum, grid.get("to_datum", "lat"))
                gauges.append({
                    "id": platform.split("_TG_")[-1], "source": "cmems_insitu", "product": product,
                    "platform": platform, "lat": round(lat, 5), "lon": round(lon, 5),
                    "institution": inst.split(";")[0].strip(), "datum": datum,
                    "to_chart_datum_m": 0.0, "use": cd,
                    **({} if cd else {"reason": f"datum '{datum}' needs an offset to chart datum"}),
                })
        elif src in SHOM_FOR:
            if shom is None:
                shom = json.loads(gauge_obs._get(f"{gauge_obs.SHOM_API}/service/tidegauges"))
            for s in shom:
                lat, lon = float(s["latitude"]), float(s["longitude"])
                if not inside(b, lat, lon):
                    continue
                meta = gauge_obs.shom_station(s["shom_id"])
                vref = meta.get("verticalRef") or {}
                cd = vref.get("zero_hydro") == "zero_hydrographique"
                use = cd and s.get("state") == "OK"
                reason = None if use else (f"state {s.get('state')}" if cd else f"vertical reference {vref}")
                gauges.append({
                    "id": s["name"], "source": "shom_refmar", "station": int(s["shom_id"]),
                    "lat": round(lat, 5), "lon": round(lon, 5), "institution": "Shom",
                    "datum": vref.get("zero_hydro", "unknown"), "msl_above_cd_m": meta.get("niveau_moyen"),
                    "to_chart_datum_m": 0.0, "use": use, **({"reason": reason} if reason else {}),
                })
        for g in gauges:
            prev = old.get((rid, g["id"]))
            if prev:
                keep_hand_edits(g, prev)
        # Keep gauges this month's lists do not show (no file that month, or
        # dropped from Shom's list) with their hand edits; a gauge that
        # vanished upstream is for a person to remove.
        found = {g["id"] for g in gauges}
        for (orid, gid), prev in old.items():
            if orid == rid and gid not in found:
                gauges.append(prev)
                print(f"{rid:24s} kept {gid} (not in month {a.month})", file=sys.stderr)
        regions[rid] = gauges
        n_use = sum(g["use"] for g in gauges)
        print(f"{rid:24s} {n_use:3d} used of {len(gauges)}", file=sys.stderr)

    # Regions this script does not draft (the OFS regions of validate_ofs.py,
    # hand-made) are kept as they are.
    for rid, gs in old_regions.items():
        if rid not in regions:
            regions[rid] = gs
    with open(a.out, "w") as f:
        json.dump({"comment": "Tide gauges per region for validate_datum.py; drafted by discover_gauges.py "
                              f"(month {a.month}), then edited by hand: {'/'.join(HAND_KEYS)}. "
                              "Regions without a separation grid (the OFS regions of validate_ofs.py, #55) "
                              "are kept as they are.",
                   "regions": regions}, f, indent=1, ensure_ascii=False)
        f.write("\n")


if __name__ == "__main__":
    main()
