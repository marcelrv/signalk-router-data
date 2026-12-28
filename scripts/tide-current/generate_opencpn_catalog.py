#!/usr/bin/env python3
"""Generate an OpenCPN grib_pi "local models" catalog from tide-current-index.json.

The OpenCPN GRIB plugin lists regional high-resolution GRIBs under
"Local models", from a catalog at
https://github.com/chartcatalogs/gribcatalog/blob/main/sources.json
(format: {"sources": [{"source", "url", "description", "areas": [{"name",
"boundary": {lat_min, lon_min, lat_max, lon_max}, "gribs": [{"name",
"url" | "cat_url"}]}]}]}).

Nothing here is hardcoded per dataset: every grib2 source in the index with
files that have a fixed http(s) download URL (no {YYYYMMDD}-style
placeholders, no ftp) becomes one catalog source, and each of its regions one
area; files without such a URL are skipped with a warning. Each GRIB is
listed with a ``cat_url`` that points to a small manifest ({"url": ...})
written next to the catalog. The catalog entries therefore only need to
change when regions are added or removed; download URLs can move by updating
the manifests on GitHub Pages.

Output (in --output-dir):
  sources.json          catalog fragment in OpenCPN format
  <source>.<region_id>.<type>[.<variant>].json
                        one manifest per GRIB: {"url": "<download url>"}

Usage:
  python scripts/tide-current/generate_opencpn_catalog.py \
      --index tide-current-index.json --output-dir _site/opencpn \
      --base-url https://marcelrv.github.io/signalk-router-data/
"""

import argparse
import hashlib
import json
import math
import os
import re
import sys
import unicodedata

GRIB_NAME = "Currents"

# Letters and punctuation that Unicode decomposition does not turn into ASCII.
ASCII_MAP = str.maketrans({
    "\u2010": "-", "\u2011": "-", "\u2012": "-", "\u2013": "-", "\u2014": "-", "\u2212": "-",
    "\u2018": "'", "\u2019": "'", "\u201c": '"', "\u201d": '"', "\u00b7": "-", "\u00d7": "x", "\u00b0": " deg",
    "\u00f8": "o", "\u00d8": "O", "\u00e6": "ae", "\u00c6": "Ae", "\u00df": "ss", "\u0142": "l", "\u0141": "L",
})


def ascii_text(text):
    """Text as plain ASCII, for display in OpenCPN.

    The JSON parser of OpenCPN 5.14.2 and older cuts every \\uXXXX escape
    short, and the name then shows as "<UTF-8 stream not valid>"
    (OpenCPN/OpenCPN#5676, fixed after 5.14.2). The shared gribcatalog rewrites
    our text with such escapes, so writing raw UTF-8 here would not help.
    """
    decomposed = unicodedata.normalize("NFKD", text.translate(ASCII_MAP))
    plain = "".join(c for c in decomposed if not unicodedata.combining(c))
    return plain.encode("ascii", "replace").decode("ascii")


def iter_coords(geometry):
    """Yield (lon, lat) pairs from a GeoJSON Polygon/MultiPolygon."""
    def walk(node):
        if node and isinstance(node[0], (int, float)):
            yield node[0], node[1]
        else:
            for child in node:
                yield from walk(child)
    yield from walk(geometry.get("coordinates", []))


def bbox(geometry):
    coords = list(iter_coords(geometry or {}))
    if not coords:
        return None
    lons = [c[0] for c in coords]
    lats = [c[1] for c in coords]
    # Round outward (floor the minimums, ceil the maximums) so the advertised
    # box never ends up smaller than the GRIB's real coverage.
    return {
        "lat_min": math.floor(min(lats) * 1000) / 1000,
        "lon_min": math.floor(min(lons) * 1000) / 1000,
        "lat_max": math.ceil(max(lats) * 1000) / 1000,
        "lon_max": math.ceil(max(lons) * 1000) / 1000,
    }


def union(a, b):
    return {
        "lat_min": min(a["lat_min"], b["lat_min"]),
        "lon_min": min(a["lon_min"], b["lon_min"]),
        "lat_max": max(a["lat_max"], b["lat_max"]),
        "lon_max": max(a["lon_max"], b["lon_max"]),
    }


def is_fixed_url(url):
    return bool(url) and url.startswith(("https://", "http://")) and "{" not in url


SAFE_PART = re.compile(r"^[A-Za-z0-9_-]+$")


def manifest_key(parts):
    """File-name-safe key for a file identity (source, region, type, variant).

    Parts that are already safe are joined with "." as they are, so names stay
    readable and stable. If any part needs sanitizing (or contains the "."
    separator), a short hash of the exact identity is appended, so distinct
    identities such as variants "+24h" and "_24h" never share a key.
    """
    parts = [p for p in parts if p]
    joined = ".".join(parts)
    if all(SAFE_PART.match(p) for p in parts):
        return joined
    digest = hashlib.sha1(json.dumps(parts).encode("utf-8")).hexdigest()[:8]
    return re.sub(r"[^A-Za-z0-9_.-]", "_", joined) + "-" + digest


def build_catalog(index, base_url):
    base_url = base_url.rstrip("/") + "/"
    sources = []
    manifests = {}
    for src in index.get("sources", []):
        if src.get("type") != "grib2":
            continue
        files = src.get("files") or []
        fixed = [f for f in files if is_fixed_url(f.get("url_template"))]
        if len(fixed) < len(files):
            print(f"warning: {src['id']}: {len(files) - len(fixed)} of {len(files)} files have no "
                  f"fixed http(s) URL, skipped", file=sys.stderr)

        areas = {}
        for f in fixed:
            rid = f["region_id"]
            box = bbox(f.get("boundary_geometry")) or bbox((src.get("region") or {}).get("boundary_geometry"))
            if box is None:
                print(f"warning: {src['id']}/{rid} has no geometry, skipped", file=sys.stderr)
                continue
            if box["lon_max"] - box["lon_min"] > 180:
                print(f"warning: {src['id']}/{rid} spans the antimeridian, skipped", file=sys.stderr)
                continue
            # The spec makes region_id + type + variant unique within a source,
            # so a region may have several files (e.g. nowcast + forecast).
            ftype = f.get("type") or "forecast"
            variant = f.get("variant")
            key = manifest_key((src["id"], rid, ftype, variant))
            if key in manifests:
                # Same identity listed twice, which the spec forbids.
                if manifests[key]["url"] != f["url_template"]:
                    print(f"error: {key} used for two different URLs", file=sys.stderr)
                    sys.exit(1)
                continue
            manifests[key] = {"url": f["url_template"]}
            area = areas.get(rid)
            if area is None:
                area = areas[rid] = {"name": ascii_text(f.get("name") or rid), "boundary": box, "gribs": []}
            else:
                # Several files per region (nowcast + forecasts): advertise the
                # union of their extents.
                area["boundary"] = union(area["boundary"], box)
            qualifier = ", ".join(p for p in (ftype if ftype != "forecast" else None, variant) if p)
            area["gribs"].append({
                "name": ascii_text(f"{GRIB_NAME} ({qualifier})") if qualifier else GRIB_NAME,
                "cat_url": f"{base_url}opencpn/{key}.json",
            })

        if areas:
            sources.append({
                "source": ascii_text(src.get("name") or src["id"]),
                # grib_pi shows one URL per source (its areas reuse it), and the
                # site only deep-links per region, so link the GRIB2 forecast map.
                "url": f"{base_url}?type=grib2",
                "description": ascii_text(src.get("description") or ""),
                "areas": sorted(areas.values(), key=lambda a: a["name"]),
            })
    return {"sources": sources}, manifests


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--index", default="tide-current-index.json")
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--base-url", required=True,
                    help="public URL of the GitHub Pages site the output is served under")
    args = ap.parse_args()

    with open(args.index, encoding="utf-8") as fh:
        index = json.load(fh)
    catalog, manifests = build_catalog(index, args.base_url)

    os.makedirs(args.output_dir, exist_ok=True)
    with open(os.path.join(args.output_dir, "sources.json"), "w", encoding="utf-8") as fh:
        json.dump(catalog, fh, indent=4)  # ASCII-only, see ascii_text()
        fh.write("\n")
    for rid, manifest in manifests.items():
        with open(os.path.join(args.output_dir, f"{rid}.json"), "w", encoding="utf-8") as fh:
            json.dump(manifest, fh)
            fh.write("\n")

    n_areas = sum(len(s["areas"]) for s in catalog["sources"])
    print(f"OpenCPN catalog: {len(catalog['sources'])} sources, {n_areas} areas -> {args.output_dir}")


if __name__ == "__main__":
    main()
