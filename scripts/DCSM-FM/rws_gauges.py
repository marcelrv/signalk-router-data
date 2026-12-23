#!/usr/bin/env python3
"""Rijkswaterstaat's own astronomical tide at the gauges in the Wadden Sea and the
Delta, reduced to harmonic constants (rws_tide.json).

dcsm_heights.py takes the mean level and the seasonal term (SA) from it,
because the model record is far too short for them: RWS's tide stands 0.15 m
(Delta) to 0.2 m (Wadden) higher in November than in May. validate_heights.py
compares with the hourly series itself, which stays in the cache.

Source: RWS WaterWebservices (ddapi20), WATHTE above NAP, ProcesType
"astronomisch", one calendar year, CC0 1.0.

Usage: rws_gauges.py --year 2026 --cache DIR
"""
import argparse
import datetime as dt
import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from dcsm_to_utcef import CANDIDATES, design_matrix  # noqa: E402

URL = "https://ddapi20-waterwebservices.rijkswaterstaat.nl/ONLINEWAARNEMINGENSERVICES/OphalenWaarnemingen"
TABLE = HERE / "rws_tide.json"
GAUGES = {
    "wadden": ["ameland.nes", "delfzijl", "denhelder.marsdiep", "denoever.waddenzee.voorhaven",
               "eemshaven.haven", "harlingen.waddenzee", "holwerd.veersteiger", "huibertgat",
               "kornwerderzand.waddenzee.buitenhaven", "lauwersoog.waddenzee", "nieuwestatenzijl.dollard",
               "schiermonnikoog.waddenzee", "terschelling.noordzee", "terschelling.west",
               "texel.oudeschild", "vlieland.haven", "wierumergronden"],
    "delta": ["breskens.veerhaven", "cadzand.2", "hansweert", "oosterschelde.roompotsluis.buiten",
              "rilland.bath", "stavenisse", "terneuzen", "vlissingen", "westkapelle", "yerseke"],
}
FITTED = CANDIDATES + ["SA"]


def series_file(cache: Path, code, year):
    return cache / f"rws_astro_{code}_{year}.npz"


def parse(doc):
    """(lat, lon, minutes since the epoch, metres above NAP) at whole hours."""
    lists = [w for w in doc.get("WaarnemingenLijst") or []
             if w["AquoMetadata"].get("ProcesType") == "astronomisch"]
    if not lists:
        raise ValueError("no astronomical tide in the answer")
    level = {}
    for m in (m for w in lists for m in w["MetingenLijst"]):
        value = m["Meetwaarde"].get("Waarde_Numeriek")
        minute = round(dt.datetime.fromisoformat(m["Tijdstip"]).timestamp() / 60)
        if minute % 60 == 0 and value is not None and abs(value) < 900:  # cm; 999999999 = no value
            level[minute] = value / 100
    t = np.array(sorted(level), dtype=np.int64)
    loc = lists[0]["Locatie"]
    return loc["Lat"], loc["Lon"], t, np.array([level[x] for x in t])


def download(code, year):
    body = {"Locatie": {"Code": code},
            "AquoPlusWaarnemingMetadata": {"AquoMetadata": {
                "Compartiment": {"Code": "OW"}, "Grootheid": {"Code": "WATHTE"},
                "Hoedanigheid": {"Code": "NAP"}, "ProcesType": "astronomisch"}},
            "Periode": {"Begindatumtijd": f"{year}-01-01T00:00:00.000+00:00",
                        "Einddatumtijd": f"{year}-12-31T23:59:00.000+00:00"}}
    req = urllib.request.Request(URL, json.dumps(body).encode(), {"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=180) as r:
        return json.load(r)


def constants(t, h):
    """({name: [amplitude m, phase deg]}, mean level m, RMS of what is left)."""
    X = design_matrix(t, FITTED, {}, {})
    coef = np.linalg.lstsq(X, h, rcond=None)[0]
    z = coef[1::2] - 1j * coef[2::2]
    return ({n: [round(float(abs(c)), 4), round(float(np.degrees(-np.angle(c)) % 360), 2)]
             for n, c in zip(FITTED, z)}, float(coef[0]), float(np.std(h - X @ coef)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--cache", type=Path, required=True, help="directory for the hourly series")
    args = ap.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    hours = (dt.date(args.year + 1, 1, 1) - dt.date(args.year, 1, 1)).days * 24
    table = {}
    for region, codes in GAUGES.items():
        for code in codes:
            f = series_file(args.cache, code, args.year)
            if not f.exists():
                lat, lon, t, h = parse(download(code, args.year))
                if len(t) < 0.98 * hours:
                    sys.exit(f"{code}: only {len(t)} of {hours} hours")
                np.savez_compressed(f, lat=lat, lon=lon, t=t, h=h)
                time.sleep(1)
            d = np.load(f)
            cons, mean, rest = constants(d["t"], d["h"])
            table[code] = {"region": region, "lat": round(float(d["lat"]), 5), "lon": round(float(d["lon"]), 5),
                           "mean_above_nap": round(mean, 4), "rest_rms": round(rest, 4), "constituents": cons}
            print(f"{code:40s} mean {mean:+.3f} m NAP, SA {cons['SA'][0]:.3f} m, "
                  f"not in these constituents {rest:.3f} m RMS")
    doc = {"source": "Rijkswaterstaat WaterWebservices, WATHTE astronomisch, metres above NAP (CC0 1.0)",
           "year": args.year, "gauges": table}
    TABLE.write_text(json.dumps(doc, indent=1) + "\n")


if __name__ == "__main__":
    main()
