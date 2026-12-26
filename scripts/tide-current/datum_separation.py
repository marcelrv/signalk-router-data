#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Catalog side of the datum separation grids (type `grib2-datum-separation`,
specs/tide-current-catalog.md section 10): one source per target datum
(SEPARATION_SOURCES), `lat_separation` for LAT and `bscd2000_separation` for
the Baltic Sea Chart Datum 2000, so a consumer that knows only LAT is never
offered a grid to another datum.

The grids are made by generate_datum_separation.py and hosted on the release
RELEASE_TAG; MANIFEST, committed beside this file, lists them with their
hashes. From it this module builds the separation sources (printed by
sources/lat_separation.py and sources/bscd2000_separation.py) and the
`datum_conversions` of each water-level
file that has a grid (used by catalog_waterlevel.py), so both always name
the same grids. A grid's file name carries its hash, so a rebuilt grid never
replaces what an older index lists. The index workflow leaves the
separations in only once it has seen every listed grid on the release
(RELEASED_ENV, set from this module's `missing`); any other run leaves them
out.

Stdlib only, no network: the collectors and generate_index.py run without
numpy.
"""

import json
import os
import sys
from datetime import datetime, timedelta, timezone

# Off: neither the separation source nor the water-level files' pointers to
# it reach the catalog (a pointer to a missing source drops its water level).
PUBLISH_TO_CATALOG = True
# Set to "1" by the index workflow once it has seen every listed grid on the
# release. Without it (a local run, a failed check) the separations stay out,
# so no index lists a grid that cannot be downloaded.
RELEASED_ENV = "LAT_SEPARATION_RELEASED"
SOURCE_ID = "lat_separation"
RELEASE_TAG = "datum-separation"
RELEASE_BASE = f"https://github.com/marcelrv/signalk-router-data/releases/download/{RELEASE_TAG}"
MANIFEST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "datum_separation.json")
VALIDATION_DIR = os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "datums", "validation"))
VALIDATION_REPORT = os.path.join(VALIDATION_DIR, "lat_separation.json")

# Target datum -> its separation source: id, gauge-validation report, and the
# catalog text. Grids of datum_separation.json go to the source of their
# `to_datum`.
SEPARATION_SOURCES = {
    "lat": {
        "id": SOURCE_ID,
        "released_env": RELEASED_ENV,
        "report": VALIDATION_REPORT,
        "name": "Datum separations to LAT for the water-level forecasts",
        "intro": ("Static grids that turn a water-level forecast of this index into a level above "
                  "Lowest Astronomical Tide (level_lat = level + separation), one per region on the grid "
                  "of its water-level file, made by signalk-router-data scripts "
                  "(https://github.com/marcelrv/signalk-router-data). LAT below mean sea level comes from "
                  "the MSL-LAT surface (datums/msl-lat.gz), which leans towards less water: use it for "
                  "an estimate of the tide above chart datum, never for under-keel clearance."),
        "url": "https://github.com/marcelrv/signalk-router-data/tree/main/scripts/EOT20",
        "tags": ["grib2", "datum", "lat", "water-level", "static"],
        "surface": True,
    },
    "bscd2000": {
        "id": "bscd2000_separation",
        "report": os.path.join(VALIDATION_DIR, "bscd2000_separation.json"),
        "name": "Datum separations to BSCD2000 for the Baltic water-level forecasts",
        "intro": ("Static grids that turn the CMEMS Baltic water-level forecast of this index into a "
                  "level above the Baltic Sea Chart Datum 2000 (BSCD2000, IHO chart datum 44, the datum "
                  "of most Baltic charts; level_bscd2000 = level + separation), one per region on the grid "
                  "of its water-level file, made by signalk-router-data scripts "
                  "(https://github.com/marcelrv/signalk-router-data). The separation is the offset of the "
                  "model level from BSCD2000 measured at the CMEMS In Situ BAL tide gauges over a year, "
                  "spread by inverse distance; each gauge's lowest monthly offset is used, so the level "
                  "leans towards less water. No value in Russian waters, on the Lithuanian coast or in German "
                  "waters, whose charts are not known to be on BSCD2000; Norwegian charts in the Kattegat region are on "
                  "LAT. Land uplift moves the offsets, so a grid counts as validated for 18 months after "
                  "the window of its offsets (and of its gauge check). Use it for an estimate of the water level above chart datum, never for "
                  "under-keel clearance."),
        "url": "https://github.com/marcelrv/signalk-router-data/tree/main/scripts/tide-current",
        "tags": ["grib2", "datum", "bscd2000", "water-level", "static"],
        "surface": False,
        # Land uplift moves the gauges against the model level by up to ~7 mm a
        # year (generate_datum_separation.OFFSETS_MAX_AGE_DAYS): a pass counts
        # this long after the end of its validation window.
        "max_age_days": 548,
        "released_env": "BSCD2000_SEPARATION_RELEASED",
    },
}

# Credit for the CMEMS mean dynamic topography a grid takes from a model's
# static files, or the model mean it takes from its monthly means (catalog id
# of the currents source -> product DOI).
_CMEMS_DOI = {
    "cmems_ibi": "https://doi.org/10.48670/moi-00027",
    "cmems_med": "https://doi.org/10.48670/mds-00359",
    "cmems_nws": "https://doi.org/10.48670/moi-00054",
}


# Name of a source whose grids take the model's own mean (model_mean), for the description.
_MEAN_NAMES = {"cmems_med": "CMEMS MED"}


# Description of the grids made from an official surface plus gauge offsets
# (generate_datum_separation.GAUGE_OFFSETS, scripts/tide-current/dcsm_datum_offsets.py).
DCSM_NOTE = ("RWS DCSM-FM (Wadden, Delta): NAP-LAT from NSGI NLLAT2018 and NLGEO2018, the surface "
             "of the Dutch charts, plus the offset of the model level from NAP measured at "
             "Rijkswaterstaat gauges (CC0). That offset keeps a seasonal margin: in winter the "
             "level reads 0.1-0.3 m below the water now (all year if the model has the seasonal cycle). "
             "No value outside NLLAT2018 (German Ems, most of the Belgian coast, Scheldt beyond the "
             "border), nor in the inner Ems/Dollard, which the model does not resolve, or behind the "
             "Haringvliet sluices.")


# Description of the NorKyst grids (generate_datum_separation.NATIVE_MEANS,
# scripts/tide-current/norkyst_mean.py); {spans} = the mean's window.
NORKYST_NOTE = ("MET Norway NorKyst v3 (Norwegian coast): mean sea level (1996-2014) above LAT from "
                "Kartverket's \"Middelvann over LAT\" (CC BY 4.0), minus the model's own mean level over "
                "a year ({spans}), based on data from MET Norway (CC BY 4.0), and {margin} m towards less "
                "water for the seasons. No value more than about 1 km (two grid cells) outside Kartverket's grid "
                "(Swedish, Danish and Russian coasts, beyond the territorial border). Norwegian charts (sjøkartnull) are on LAT north of Utsira; "
                "from Utsira to Sweden they lie 0.2 m below LAT (0.3 m in the inner Oslofjord), so there the "
                "level reads that much lower against the chart. A grid counts as validated for 18 months "
                "after the end of its mean's window, then the mean is recomputed and checked again.")


# Description of the BAL grids (generate_datum_separation.GAUGE_OFFSETS,
# scripts/tide-current/bal_datum_offsets.py).
BAL_NOTE = ("CMEMS BAL: model level (sla) plus its offset from BSCD2000 measured at the tide gauges of "
            "SMHI, FMI, the Estonian Environment Agency, TalTech (MSI), LEGMC, IMGW-PIB, DMI and the "
            "Danish Coastal Authority (CMEMS In Situ TAC). "
            "Generated using E.U. Copernicus Marine Service Information "
            "(https://doi.org/10.48670/moi-00010, https://doi.org/10.48670/moi-00032).")


def published(to_datum: str = "lat") -> bool:
    """True when the index workflow found every grid to `to_datum` on the
    release. Each target has its own variable, so grids to one datum that
    failed to upload do not take the others out of the catalog."""
    env = SEPARATION_SOURCES.get(to_datum, {}).get("released_env")  # an unknown target: never
    return PUBLISH_TO_CATALOG and bool(env) and os.environ.get(env) == "1"


def missing(released_names, manifest: dict | None = None, to_datum: str | None = None) -> list:
    """Listed grids (to `to_datum`, else all) that are not among the release's asset names."""
    names = set(released_names)
    return [g["filename"] for g in (manifest or load())["grids"]
            if g["filename"] not in names and to_datum in (None, g.get("to_datum", "lat"))]


def load(path: str | None = None) -> dict:
    """The committed list of grids; an empty one when there is none."""
    path = path or MANIFEST
    if not os.path.exists(path):
        return {"grids": []}
    with open(path) as f:
        return json.load(f)


def load_validation(path: str | None = None, to_datum: str = "lat") -> dict:
    """The committed tide-gauge validation report of the grids to `to_datum`;
    empty when absent."""
    path = path or SEPARATION_SOURCES[to_datum]["report"]
    if not os.path.exists(path):
        return {"regions": {}}
    with open(path) as f:
        return json.load(f)


def is_validated(grid: dict, report: dict | None = None, now: datetime | None = None) -> bool:
    """True only when `grid` passed tide-gauge validation for its exact sha256
    (in `report`, else the report of the grid's target datum), and, for a
    target with a `max_age_days`, both the report's window and that of the
    grid's gauge offsets (`gauge_offsets.window_end`, which also stops the
    build) ended within it; for a grid whose `model_mean` gives a
    `max_age_days`, its `window_end` ended within that."""
    to_datum = grid.get("to_datum", "lat")
    rep = load_validation(to_datum=to_datum) if report is None else report
    entry = (rep.get("regions") or {}).get(grid.get("region_id"))
    if not isinstance(entry, dict):
        return False
    limit = SEPARATION_SOURCES.get(to_datum, {}).get("max_age_days")
    if limit is not None:
        try:
            ends = [datetime.fromisoformat(rep["end"]),
                    datetime.fromisoformat(grid["gauge_offsets"]["window_end"])]
            if ((now or datetime.now(timezone.utc)) - min(ends)).days > limit:
                return False
        except (KeyError, TypeError, ValueError):  # missing, or a date without a time zone
            return False
    mean = grid.get("model_mean")
    if isinstance(mean, dict) and "max_age_days" in mean:
        # A model mean of this repository's own (generate_datum_separation.NATIVE_MEANS)
        # lapses this long after its window, whatever the target datum.
        try:
            end = datetime.fromisoformat(mean["window_end"])
            if ((now or datetime.now(timezone.utc)) - end).days > int(mean["max_age_days"]):
                return False
        except (KeyError, TypeError, ValueError):
            return False
    sha = grid.get("sha256")
    return bool(sha) and entry.get("verdict") == "pass" and entry.get("sha256") == sha


def conversions_for(currents_source_id: str, rid: str, vertical_datum: str,
                    manifest: dict | None = None) -> list:
    """`datum_conversions` of the water-level file of region `rid` (of the currents
    source `currents_source_id`) on `vertical_datum`."""
    grids = [g for g in (manifest or load())["grids"] if published(g.get("to_datum", "lat"))]
    return [{"to_datum": g["to_datum"], "source_id": SEPARATION_SOURCES[g["to_datum"]]["id"], "region_id": rid}
            for g in grids if g["currents_source_id"] == currents_source_id
            and g["region_id"] == rid and g["from_datum"] == vertical_datum]


def _polygon(b: dict) -> list:
    return [[[b["min_lon"], b["min_lat"]], [b["max_lon"], b["min_lat"]],
             [b["max_lon"], b["max_lat"]], [b["min_lon"], b["max_lat"]],
             [b["min_lon"], b["min_lat"]]]]


def _month(day: str) -> str:
    """'2025-11-01' -> 'Nov 2025'."""
    return datetime.strptime(day[:10], "%Y-%m-%d").strftime("%b %Y")


def _last_day(day: str) -> str:
    """The day before an exclusive end date."""
    return (datetime.strptime(day[:10], "%Y-%m-%d") - timedelta(days=1)).strftime("%Y-%m-%d")


def source(manifest: dict | None = None, validation: dict | None = None,
           to_datum: str = "lat") -> dict | None:
    """The `grib2-datum-separation` source of the grids to `to_datum`, or None
    when no such grid is listed."""
    manifest = manifest or load()
    spec = SEPARATION_SOURCES[to_datum]
    grids = [g for g in manifest["grids"] if g.get("to_datum", "lat") == to_datum]
    if not grids:
        return None
    report = load_validation(to_datum=to_datum) if validation is None else validation
    files = [{
        "filename": g["filename"],
        "url": f"{RELEASE_BASE}/{g['filename']}",
        "sha256": g["sha256"],
        "size_bytes": g["size_bytes"],
        "region_id": g["region_id"],
        "from_datum": g["from_datum"],
        "to_datum": g["to_datum"],
        "datum_method": g["datum_method"],
        "datum_validated": is_validated(g, report),
    } for g in grids]
    polygons = [_polygon(g["bounds"]) for g in grids]
    pts = [pt for poly in polygons for ring in poly for pt in ring]
    dois = sorted({_CMEMS_DOI[g["currents_source_id"]] for g in grids
                   if g["currents_source_id"] in _CMEMS_DOI and g.get("mdt")})
    mean_dois = sorted({_CMEMS_DOI[g["currents_source_id"]] for g in grids
                        if g["currents_source_id"] in _CMEMS_DOI and g.get("model_mean")})
    parts = [spec["intro"]]
    if spec["surface"]:
        parts.append(manifest["surface_attribution"] + ".")
    if dois:
        parts.append("Mean dynamic topography of the model water levels: Generated using E.U. "
                     f"Copernicus Marine Service Information ({', '.join(dois)}).")
    means = sorted({(_MEAN_NAMES.get(g["currents_source_id"], g["currents_source_id"]),
                     g["model_mean"]["first_month"], g["model_mean"]["last_month"])
                    for g in grids if g.get("model_mean") and g["currents_source_id"] in _CMEMS_DOI})
    if means:
        spans = "; ".join(f"{n}, {a[:4]}-{a[4:]} to {b[:4]}-{b[4:]}" for n, a, b in means)
        parts.append("Model mean level over whole months, in place of a mean dynamic topography "
                     f"({spans}): Generated using E.U. Copernicus Marine Service Information "
                     f"({', '.join(mean_dois)}).")
    if any(g.get("gauge_offsets") and g["currents_source_id"] == "rws_dcsm" for g in grids):
        parts.append(DCSM_NOTE)
    if any(g["currents_source_id"] == "cmems_bal" for g in grids):
        parts.append(BAL_NOTE)
    norkyst = sorted({(g["model_mean"]["window_start"][:10], g["model_mean"]["window_end"][:10],
                       g["model_mean"].get("margin_m", 0.0))
                      for g in grids if g["currents_source_id"] == "norkyst" and g.get("model_mean")})
    if norkyst:
        # the window's end is exclusive: name the last month it takes
        spans = "; ".join(f"{_month(a)} to {_month(_last_day(b))}" for a, b, _ in norkyst)
        margin = "/".join(sorted({f"{m:g}" for _, _, m in norkyst}))
        parts.append(NORKYST_NOTE.format(spans=spans, margin=margin))
    return {
        "id": spec["id"],
        "source": "signalk-router-data",
        "type": "grib2-datum-separation",
        "quantity": "datum_separation",
        "units": "m",
        "name": spec["name"],
        "description": " ".join(parts),
        "contributor": "signalk-router-data",
        "url": spec["url"],
        "tags": list(spec["tags"]),
        "region": {
            "name": "Regions of the water-level forecasts",
            "bounding_box": {"min_lat": min(p[1] for p in pts), "min_lon": min(p[0] for p in pts),
                             "max_lat": max(p[1] for p in pts), "max_lon": max(p[0] for p in pts)},
            "boundary_geometry": {"type": "MultiPolygon", "coordinates": polygons},
        },
        "update_check": {"method": "sha256", "last_checked": ""},
        "files": files,
    }


if __name__ == "__main__":
    # The release's asset names, one per line, on stdin: lists the grids to
    # the target datum in argv[1] (default lat) still missing there and
    # exits 1 if there are any.
    gone = missing((line.strip() for line in sys.stdin), to_datum=sys.argv[1] if len(sys.argv) > 1 else "lat")
    for name in gone:
        print(name)
    sys.exit(1 if gone else 0)
