#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Catalog builder for water-level sources (type `grib2-waterlevel`).

Used by the source collectors in sources/ so that each does not carry its own
copy: given a collector's currents source (type `grib2`) and its region
configs, `waterlevel_source` returns the matching water-level source, or None
when no region qualifies. The currents source is never modified.

Stdlib only (the collectors and generate_index.py run without numpy).
See specs/tide-current-catalog.md (water level) for the format.
"""

import copy
import json
import sys

import datum_separation
import ofs_validation
from datum_vocab import CHART_DATUMS, DATUM_TAGS, METHODS_FOR_DATUM, wl_filename

_NOT_CHART_DATUM = ("Model level, NOT chart datum: do not add it to charted depths or "
                    "use it as a depth reference.")
# What a provider_field file on a chart datum says about its level.
_PROVIDER_DATUM_NOTE = {
    "mllw": "Level above Mean Lower Low Water (US chart datum), from the provider's own field. "
            "MLLW is the average of the daily lowest tides, so the level is often below zero.",
    "lwd": "Level above the lake's Low Water Datum (Great Lakes chart datum), from the "
           "provider's own field.",
}
# Gauge-validation reports of provider_field water level (#55), per currents
# source, with the predicate that says a region passed. The generator checks
# the same predicate (and the binding) before it writes such a file.
VALIDATION_REPORTS = {
    "nos_ofs": (ofs_validation.REPORT_PATH, ofs_validation.passed),
}


def provider_field_validated(source_id: str, rid: str, datum: str, reports=None) -> bool:
    """True when `rid` of `source_id` passed gauge validation as a
    provider_field level on `datum` (a chart datum). `reports`: source id ->
    report, instead of reading the file (tests)."""
    if datum not in CHART_DATUMS or source_id not in VALIDATION_REPORTS:
        return False
    path, passed = VALIDATION_REPORTS[source_id]
    if reports is None:
        try:
            with open(path) as f:
                report = json.load(f)
        except (OSError, ValueError) as e:
            print(f"{source_id}: validation report unreadable: {e}", file=sys.stderr)
            return False
    else:
        report = reports.get(source_id)
    # The index is rebuilt weekly: stop saying validated before the pass expires.
    r = passed(rid, report, margin_days=ofs_validation.CATALOG_EXPIRY_MARGIN_DAYS)
    return r is not None and r.get("vertical_datum") == datum


def _title(currents_name: str) -> str:
    """'Surface Current Forecasts — X (Y)' -> 'Water Level Forecasts — X (Y)'."""
    _, sep, rest = currents_name.partition(" — ")
    return f"Water Level Forecasts — {rest}" if sep else f"Water Level Forecasts — {currents_name}"


def _datum_of(rid: str, cfg: dict) -> tuple[str, str]:
    datum = cfg.get("vertical_datum")
    if datum not in DATUM_TAGS:
        raise ValueError(f"{rid}: vertical_datum {datum!r} is not one of {', '.join(DATUM_TAGS)}")
    method = cfg.get("datum_method") or ("raw" if datum == "model_native" else None)
    if method not in METHODS_FOR_DATUM[datum]:
        raise ValueError(f"{rid}: datum_method {method!r} is not allowed with vertical_datum "
                         f"{datum!r} (allowed: {', '.join(METHODS_FOR_DATUM[datum])})")
    return datum, method


def release_notes_cell(rid: str, cfg: dict, release_base: str) -> str:
    """Markdown cell for the release-notes "Water level" column."""
    if cfg.get("waterlevel", True) is False:
        return "—"
    try:
        datum, _ = _datum_of(rid, cfg)
    except ValueError as e:
        # Bad water-level config must never fail the release-notes step,
        # which runs before the currents upload.
        print(f"warning: release notes: {e}; water-level cell left empty", file=sys.stderr)
        return "—"
    fname = wl_filename(rid, datum)
    note = "model level (not chart datum)" if datum == "model_native" else f"datum: {datum}"
    return f"[{fname}]({release_base.rstrip('/')}/{fname}) — {note}"


def _polygons(geometry: dict) -> list:
    """The polygons (each a list of rings) of a Polygon or MultiPolygon geometry."""
    kind = geometry.get("type") if isinstance(geometry, dict) else None
    if kind == "Polygon":
        return [geometry["coordinates"]]
    if kind == "MultiPolygon":
        return list(geometry["coordinates"])
    raise ValueError(f"boundary_geometry must be a Polygon or MultiPolygon, got {kind!r}")


def _bbox(polygons: list) -> dict:
    pts = [pt for poly in polygons for ring in poly for pt in ring]
    lons = [p[0] for p in pts]
    lats = [p[1] for p in pts]
    return {"min_lat": min(lats), "min_lon": min(lons), "max_lat": max(lats), "max_lon": max(lons)}


def waterlevel_source(currents_source: dict, regions: dict, release_base: str,
                      attribution: str, *, name: str | None = None,
                      region_name: str | None = None,
                      drop_latest_cycle: bool = False, reports: dict | None = None) -> dict | None:
    """Water-level source for `currents_source`, or None if no region has water level.

    `regions` maps region_id -> region config (needs `vertical_datum`; optional
    `datum_method`, and `waterlevel: False` to opt a region out). Only regions
    present in `currents_source["files"]` are emitted, so a water-level file is
    never advertised without its currents file on the same grid; a region with
    several currents files (`variant`s, as BSH's per-day files) gets one
    water-level file, from its first currents entry. `attribution` is the
    licence/credit text of the data provider, added to the description.

    Optional overrides, for a source whose currents are not ours (BSH): `name`
    and `region_name` replace the derived title and region name, and
    `drop_latest_cycle` leaves out `update_check.latest_cycle` (the currents'
    cycle, not that of the water-level release).

    A `provider_field` file on a chart datum gets `datum_validated` (from
    VALIDATION_REPORTS, or `reports`: currents source id -> report, for
    tests). Such a region without a (current) pass is left out and reported:
    its file is never advertised as on a chart datum it was not validated on,
    and the generator does not write it either.
    """
    base = release_base.rstrip("/")
    separations = datum_separation.load()
    files = []
    resolved = []
    seen = set()
    for cf in currents_source["files"]:
        rid = cf["region_id"]
        cfg = regions.get(rid)
        if cfg is None or cfg.get("waterlevel", True) is False or rid in seen:
            continue
        seen.add(rid)
        datum, method = _datum_of(rid, cfg)
        validated = None
        if method == "provider_field" and datum in CHART_DATUMS:
            validated = provider_field_validated(currents_source["id"], rid, datum, reports)
            if not validated:
                print(f"{rid}: water level left out: provider_field on {datum} without a "
                      f"validated pass", file=sys.stderr)
                continue
        resolved.append((datum, method))
        note = (_NOT_CHART_DATUM if datum == "model_native"
                else _PROVIDER_DATUM_NOTE.get(datum, "") if method == "provider_field" else "")
        files.append({
            "region_id": rid,
            "name": f"{cf['name']} (water level)",
            "description": f"Water level forecast on the same grid as the surface currents "
                           f"of this region. {note}".strip(),
            "boundary_geometry": copy.deepcopy(cf["boundary_geometry"]),
            "type": "forecast",
            "url_template": f"{base}/{wl_filename(rid, datum)}",
            "forecast_hours": list(cf["forecast_hours"]),
            "cycle_hours": list(cf["cycle_hours"]),
            "currents_region_id": rid,
            "vertical_datum": datum,
            "datum_method": method,
        })
        if validated is not None:
            files[-1]["datum_validated"] = validated
        conversions = datum_separation.conversions_for(currents_source["id"], rid, datum,
                                                       separations)
        if conversions:
            files[-1]["datum_conversions"] = conversions
    if not files:
        return None

    polygons = [p for f in files for p in _polygons(f["boundary_geometry"])]
    tags = [t for t in currents_source.get("tags", [])
            if t not in ("ocean-currents", "high-density", "water-level")]
    tags += ["water-level"]
    if any(d == "model_native" for d, _ in resolved):
        tags += ["model-datum"]

    parts = [
        "Gridded water level (sea surface height) forecasts, published with the surface "
        f"currents source '{currents_source['id']}' on the same grids and extracted by "
        "signalk-router-data scripts (https://github.com/marcelrv/signalk-router-data).",
    ]
    if any(d == "model_native" for d, _ in resolved):
        parts.append(_NOT_CHART_DATUM + " Each file states its vertical datum.")
    if attribution:
        parts.append(attribution)

    source = {
        "id": f"{currents_source['id']}_waterlevel",
        "source": currents_source["source"],
        "type": "grib2-waterlevel",
        "quantity": "water_level",
        "units": "m",
        "currents_source_id": currents_source["id"],
        "name": name or _title(currents_source["name"]),
        "description": " ".join(parts),
        "contributor": currents_source["contributor"],
        "url": currents_source["url"],
        "tags": tags,
        "region": {
            "name": region_name or currents_source["region"].get("name", ""),
            "bounding_box": _bbox(polygons),
            "boundary_geometry": {"type": "MultiPolygon", "coordinates": polygons},
        },
        "update_check": copy.deepcopy(currents_source["update_check"]),
        "files": files,
    }
    if drop_latest_cycle:
        source["update_check"].pop("latest_cycle", None)
    if len(set(resolved)) == 1:
        source["vertical_datum"], source["datum_method"] = resolved[0]
    return source


def emit(currents_source: dict, regions: dict, release_base: str,
         publish_waterlevel: bool, attribution: str, **overrides) -> list:
    """What a collector prints: [currents_source] or [currents_source, waterlevel_source].
    `overrides` are passed to waterlevel_source.

    If the water-level source cannot be built, the currents source is still
    emitted, with a stub water-level source that generate_index rejects and
    reports (so the problem is not silent and the currents are never lost).
    """
    out = [currents_source]
    if publish_waterlevel:
        try:
            wl = waterlevel_source(currents_source, regions, release_base, attribution,
                                   **overrides)
        except Exception as e:  # noqa: BLE001
            msg = f"{type(e).__name__}: {e}"
            print(f"{currents_source['id']}: water-level source not built: {msg}", file=sys.stderr)
            wl = {"id": f"{currents_source['id']}_waterlevel", "type": "grib2-waterlevel",
                  "build_error": msg}
        if wl is not None:
            out.append(wl)
    return out
