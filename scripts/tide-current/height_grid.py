#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
UTCEF 1.2.0 height grids (specs/utcef-specification.md, 4.3 and 5.4): write one
into a currents file, read it back and check it against the specification.

The reading and checking part is stdlib only, because the catalog collector
(sources/utcef_regions.py) uses it. encode() and decode() need numpy.
"""
import hashlib
import json
import math
import os
import re
import zipfile

from datum_vocab import DATUM_METHODS, METHODS_FOR_DATUM

CONTENT = "height_grid"
SCHEMA_VERSION = "1.2.0"
# chart_datum of a height grid -> catalog vertical_datum
CHART_DATUMS = {"LAT": "lat", "MLLW": "mllw", "MSL": "msl"}
AMPLITUDE_UNITS = {"millimeters": 1000, "tenths_of_millimeters": 10000}  # steps per metre
FLAG_DRIES = 1
BBOX_MARGIN = 0.01  # degrees a summary bbox may exceed the nodes on each side


class HeightGridError(ValueError):
    pass


# ── checks (stdlib) ─────────────────────────────────────────────────────────

def _ints(v, n, lo, hi):
    return (isinstance(v, list) and len(v) == n
            and all(type(x) is int and lo <= x <= hi for x in v))


def _number(v):
    return type(v) in (int, float) and math.isfinite(v)


def _is_bbox(v):
    return isinstance(v, list) and len(v) == 4 and all(_number(x) for x in v) and v[0] <= v[2] and v[1] <= v[3]


def _is_1_2(version):
    """1.2.0 or a later 1.x"""
    m = re.fullmatch(r"1\.(\d+)\.\d+", version) if isinstance(version, str) else None
    return bool(m) and int(m[1]) >= 2


def problems(doc) -> list:
    """What makes a height grid document invalid; empty when it is valid."""
    if not isinstance(doc, dict) or not isinstance(doc.get("metadata"), dict) \
            or not isinstance(doc.get("height_grid"), dict):
        return ["not a height grid document"]
    meta, hg, out = doc["metadata"], doc["height_grid"], []
    if meta.get("content") != CONTENT:
        out.append(f"metadata.content is {meta.get('content')!r}")
    if not _is_1_2(meta.get("schema_version")):
        out.append(f"schema_version {meta.get('schema_version')!r} is not 1.2.0 or a later 1.x")
    for key in ("dataset_version", "last_updated", "title", "copyright", "license"):
        if not (isinstance(meta.get(key), str) and meta[key]):
            out.append(f"metadata.{key} is missing")
    if not (isinstance(meta.get("data_sources"), list) and meta["data_sources"]):
        out.append("metadata.data_sources is missing")
    region = meta.get("region")
    if not (isinstance(region, dict) and region.get("name") and _is_bbox(region.get("bbox"))):
        out.append("metadata.region is missing or invalid")
    if "members" in meta:
        out.append("a height grid must not declare members")

    grid = hg.get("grid")
    if not (isinstance(grid, dict) and all(_number(grid.get(k)) for k in ("lon0", "lat0", "dlon", "dlat"))
            and grid["dlon"] > 0 and grid["dlat"] > 0
            and all(type(grid.get(k)) is int and 0 < grid[k] <= 1000000 for k in ("nx", "ny"))
            and -360 <= grid["lon0"] <= 360 and grid["lon0"] + (grid["nx"] - 1) * grid["dlon"] <= 360
            and -90 <= grid["lat0"] and grid["lat0"] + (grid["ny"] - 1) * grid["dlat"] <= 90):
        return out + ["height_grid.grid is missing or invalid"]
    units = hg.get("units")
    units = units if isinstance(units, dict) else {}
    if units.get("height") != "millimeters" or units.get("phase") != "decidegrees" \
            or units.get("amplitude", "millimeters") not in AMPLITUDE_UNITS:
        out.append(f"unknown units {hg.get('units')!r}")

    i, j = hg.get("i"), hg.get("j")
    n = len(i) if isinstance(i, list) else 0
    if n == 0 or not _ints(i, n, 0, grid["nx"] - 1) or not _ints(j, n, 0, grid["ny"] - 1):
        return out + ["i and j must be equally long arrays of lattice indices"]
    if len(set(zip(i, j))) != n:
        out.append("a lattice position occurs twice")
    if not _ints(hg.get("mean_sea_level"), n, -100000, 100000):
        out.append("mean_sea_level is missing or invalid")
    constituents = hg.get("constituents")
    if not isinstance(constituents, dict) or not constituents:
        out.append("constituents is missing or empty")
        constituents = {}
    for name, c in constituents.items():
        if not (isinstance(c, dict) and _ints(c.get("amplitude"), n, 0, 1000000)
                and _ints(c.get("phase_g"), n, 0, 3599)):
            out.append(f"constituent {name}: amplitude or phase_g is missing or invalid")
    if "flags" in hg and not _ints(hg["flags"], n, 0, 2 ** 31 - 1):
        out.append("flags is invalid")
    return out + _vertical_problems(meta.get("vertical"), hg, n)


def _vertical_problems(vertical, hg, n):
    if not isinstance(vertical, dict):
        return ["metadata.vertical is missing"]
    datum = vertical.get("chart_datum")
    if datum not in CHART_DATUMS:
        return [f"chart_datum {datum!r} is not allowed for a height grid"]
    out, method = [], vertical.get("datum_method")
    sources = vertical.get("datum_sources")
    if sources is None:
        methods = [method]
        if "datum_source" in hg:
            out.append("datum_source without vertical.datum_sources")
    elif not (isinstance(sources, list) and sources
              and all(isinstance(s, dict) and s.get("note") for s in sources)):
        return ["vertical.datum_sources is invalid"]
    else:
        methods = [s.get("datum_method") for s in sources]
        if not _ints(hg.get("datum_source"), n, 0, len(sources) - 1):
            out.append("datum_source is missing or invalid")
        if method != (methods[0] if all(m == methods[0] for m in methods) else None):
            out.append("vertical.datum_method does not agree with datum_sources")
    for m in methods:
        if m not in DATUM_METHODS or m not in METHODS_FOR_DATUM[CHART_DATUMS[datum]]:
            out.append(f"datum_method {m!r} is not allowed with chart_datum {datum!r}")
    return out


def node_bbox(doc):
    g, hg = doc["height_grid"]["grid"], doc["height_grid"]
    return [g["lon0"] + min(hg["i"]) * g["dlon"], g["lat0"] + min(hg["j"]) * g["dlat"],
            g["lon0"] + max(hg["i"]) * g["dlon"], g["lat0"] + max(hg["j"]) * g["dlat"]]


def summary(doc) -> dict:
    """The `summary` of a member entry. The bbox is rounded outwards."""
    v, b = doc["metadata"]["vertical"], node_bbox(doc)
    out = {"chart_datum": v["chart_datum"]}
    if v.get("datum_method"):
        out["datum_method"] = v["datum_method"]
    out["nodes"] = len(doc["height_grid"]["i"])
    out["bbox"] = [math.floor(round(b[0] * 1e4, 5)) / 1e4, math.floor(round(b[1] * 1e4, 5)) / 1e4,
                   math.ceil(round(b[2] * 1e4, 5)) / 1e4, math.ceil(round(b[3] * 1e4, 5)) / 1e4]
    return out


def summary_problems(got, doc) -> list:
    if not isinstance(got, dict):
        return ["the member entry has no summary"]
    want, out = summary(doc), []
    for key in ("chart_datum", "datum_method", "nodes"):
        if got.get(key) != want.get(key):
            out.append(f"summary {key} is {got.get(key)!r}, the grid has {want.get(key)!r}")
    box, nodes = got.get("bbox"), node_bbox(doc)
    if not _is_bbox(box):
        return out + ["summary bbox is missing or invalid"]
    outside = [nodes[0] - box[0], nodes[1] - box[1], box[2] - nodes[2], box[3] - nodes[3]]
    if not all(-1e-9 <= d <= BBOX_MARGIN + 1e-9 for d in outside):
        out.append(f"summary bbox {box} does not fit the nodes {[round(x, 5) for x in nodes]}")
    return out


# ── the ZIP container (stdlib) ──────────────────────────────────────────────

def read_primary(z: zipfile.ZipFile):
    """(member name, document) of the primary member: the first *.json."""
    name = next((n for n in z.namelist() if n.endswith(".json")), None)
    if name is None:
        raise HeightGridError("no JSON member")
    return name, json.loads(z.read(name))


def _bad_name(name):
    return not isinstance(name, str) or not name.endswith(".json") or any(s in name for s in ("/", "\\", ".."))


def read_member(z: zipfile.ZipFile, primary: dict):
    """The height grid document of an open UTCEF file, or None when the file has
    none. Raises HeightGridError, and nothing else, when it cannot be read or does
    not meet the specification: a bad member must not cost the file its currents."""
    try:
        return _read_member(z, primary)
    except HeightGridError:
        raise
    except Exception as e:  # zlib.error, RecursionError, RuntimeError (encrypted), ...
        raise HeightGridError(f"{type(e).__name__}: {e}") from e


def _read_member(z, primary):
    meta = primary["metadata"]
    if meta.get("content") == CONTENT:  # a heights-only file
        if (primary.get("dataset") or {}).get("features") != []:
            raise HeightGridError("a primary height grid needs an empty dataset")
        entry, doc = None, primary
    else:
        members = meta.get("members", [])
        if not isinstance(members, list) or not all(isinstance(m, dict) for m in members):
            raise HeightGridError("metadata.members is invalid")
        if members and not _is_1_2(meta.get("schema_version")):
            raise HeightGridError(f"members with schema_version {meta.get('schema_version')!r}")
        entries = [m for m in members if m.get("content") == CONTENT]
        if not entries:
            return None
        if len(entries) > 1:
            raise HeightGridError("more than one height grid")
        entry, name = entries[0], entries[0].get("name")
        if _bad_name(name) or z.namelist().count(name) != 1 or [m.get("name") for m in members].count(name) != 1:
            raise HeightGridError(f"member {name!r} is missing, repeated or has a bad name")
        info, size = z.getinfo(name), entry.get("size_bytes")
        if type(size) is not int or info.file_size != size:
            raise HeightGridError(f"member {name} has {info.file_size} bytes, declared {size!r}")
        raw = z.read(name)
        if "sha256" in entry and hashlib.sha256(raw).hexdigest() != entry["sha256"]:
            raise HeightGridError(f"member {name} does not match its sha256")
        doc = json.loads(raw)
    found = problems(doc)
    if not found and entry is not None:
        found = summary_problems(entry.get("summary"), doc)
    if found:
        raise HeightGridError("; ".join(found))
    return doc


def read(path):
    """The height grid document of a UTCEF file, or None."""
    with zipfile.ZipFile(path) as z:
        return read_member(z, read_primary(z)[1])


def _dumps(doc) -> bytes:
    return json.dumps(doc, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode()


def add_to_file(path, doc, out=None):
    """Put a height grid in a currents UTCEF file, replacing the one it has.

    The primary member stays first and its dataset is unchanged; only its
    schema_version and metadata.members change."""
    found = problems(doc)
    if found:
        raise HeightGridError("; ".join(found))
    out = out or path
    with zipfile.ZipFile(path) as z:
        name, primary = read_primary(z)
        meta = primary["metadata"]
        if meta.get("content") == CONTENT:
            raise HeightGridError(f"{path} is a heights-only file")
        old = {m["name"] for m in meta.get("members", []) if m.get("content") == CONTENT}
        others = [(n, z.read(n)) for n in z.namelist() if n != name and n not in old]
    member = name[:-len(".json")] + ".heights.json"
    if member in dict(others):
        raise HeightGridError(f"{path} has another member named {member}")
    raw = _dumps(doc)
    if not _is_1_2(meta["schema_version"]):
        meta["schema_version"] = SCHEMA_VERSION
    meta["members"] = [m for m in meta.get("members", []) if m.get("content") != CONTENT] + [
        {"name": member, "content": CONTENT, "sha256": hashlib.sha256(raw).hexdigest(),
         "size_bytes": len(raw), "summary": summary(doc)}]
    tmp = f"{out}.tmp"
    try:
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
            for n, data in [(name, _dumps(primary)), (member, raw), *others]:
                z.writestr(n, data)
        read(tmp)
        os.replace(tmp, out)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


# ── numbers (numpy) ─────────────────────────────────────────────────────────

def encode(h0, constants, amplitude_unit="millimeters") -> dict:
    """mean_sea_level and constituents from metres and complex A exp(-ig) (metres).
    A constituent that rounds to zero at every node is left out."""
    import numpy as np
    if amplitude_unit not in AMPLITUDE_UNITS:
        raise HeightGridError(f"unknown amplitude unit {amplitude_unit!r}")
    if not np.isfinite(h0).all() or not all(np.isfinite(z).all() for z in constants.values()):
        raise HeightGridError("a mean level or constant is not a finite number")
    cons = {}
    for name, z in constants.items():
        amp = np.rint(np.abs(z) * AMPLITUDE_UNITS[amplitude_unit]).astype(int)
        phase = np.rint(np.degrees(-np.angle(z)) * 10).astype(int) % 3600
        phase[amp == 0] = 0
        if amp.any():
            cons[name] = {"amplitude": amp.tolist(), "phase_g": phase.tolist()}
    units = {"height": "millimeters", "phase": "decidegrees"}
    if amplitude_unit != "millimeters":
        units["amplitude"] = amplitude_unit
    return {"units": units, "mean_sea_level": np.rint(np.asarray(h0) * 1000).astype(int).tolist(),
            "constituents": cons}


def decode(doc):
    """(lon, lat, h0 in metres, {name: A exp(-ig) in metres}) of a valid document."""
    import numpy as np
    hg = doc["height_grid"]
    g = hg["grid"]
    per_m = AMPLITUDE_UNITS[hg["units"].get("amplitude", "millimeters")]
    constants = {n: np.array(c["amplitude"]) / per_m * np.exp(-1j * np.radians(np.array(c["phase_g"]) / 10))
                 for n, c in hg["constituents"].items()}
    return (g["lon0"] + np.array(hg["i"]) * g["dlon"], g["lat0"] + np.array(hg["j"]) * g["dlat"],
            np.array(hg["mean_sea_level"]) / 1000, constants)
