#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
# See the LICENSE file in the repository root, or <https://www.gnu.org/licenses/>.
"""Collector: discover UTCEF region files and yield one source entry per file."""
import glob
import hashlib
import json
import os
import sys
import zipfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import height_grid  # noqa: E402


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            buf = f.read(65536)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def read_file(utcef_path: str) -> tuple:
    """(primary metadata, file fields of its height grid, error or None).

    The fields are those of the catalog specification, section 3.4; empty for
    a file without a height grid."""
    with zipfile.ZipFile(utcef_path) as z:
        _, primary = height_grid.read_primary(z)
        try:
            doc = height_grid.read_member(z, primary)
        except height_grid.HeightGridError as e:
            return primary["metadata"], {}, f"height grid: {e}"
    if doc is None:
        return primary["metadata"], {}, None
    currents = any((f.get("properties") or {}).get("prediction_method") != "harmonic_constituents_heights"
                   for f in primary["dataset"]["features"])
    vertical = doc["metadata"]["vertical"]
    fields = {"contents": ["currents", "water_level"] if currents else ["water_level"],
              "vertical_datum": height_grid.CHART_DATUMS[vertical["chart_datum"]]}
    if vertical.get("datum_method"):
        fields["datum_method"] = vertical["datum_method"]
    return primary["metadata"], fields, None


def main():
    repo_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    pattern = os.path.join(repo_root, "regions", "**/*.utcef")
    files = sorted(glob.glob(pattern, recursive=True))

    sources = []
    for path in files:
        meta, contents, error = read_file(path)
        bbox = meta["region"]["bbox"]
        rel = os.path.relpath(path, repo_root)
        sha = sha256_file(path)
        size = os.path.getsize(path)
        region_id = os.path.splitext(os.path.basename(path))[0]

        # Optional per-file catalog hints (metadata.catalog, written by the
        # generator — e.g. scripts/NOAA/): provider code, attribution URL,
        # contributor and tags. Absent (all FES2014-era files) -> the
        # historical FES2014 defaults below.
        cat = meta.get("catalog") or {}

        tags = cat.get("tags", ["utcef", "tidal", "currents", "fes2014", "regional"])
        if contents and "water-level" not in tags:
            tags = [*tags, "water-level"]

        source = {
            "id": f"utcef_{region_id}",
            "source": cat.get("source", "fes2014"),
            "type": "utcef",
            "name": meta.get("title", region_id),
            "description": meta.get("description", ""),
            "contributor": cat.get("contributor", meta.get("copyright", "CNES/CLS")),
            "url": cat.get("url", "https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/global-tide-fes.html"),
            "tags": tags,
            "region": {
                "name": meta.get("title", region_id),
                "bounding_box": {
                    "min_lat": bbox[1],
                    "min_lon": bbox[0],
                    "max_lat": bbox[3],
                    "max_lon": bbox[2],
                },
                "boundary_geometry": {
                    "type": "Polygon",
                    "coordinates": [[
                        [bbox[0], bbox[1]],
                        [bbox[2], bbox[1]],
                        [bbox[2], bbox[3]],
                        [bbox[0], bbox[3]],
                        [bbox[0], bbox[1]],
                    ]],
                },
            },
            "update_check": {
                "method": "sha256",
                "last_checked": "",
            },
            "files": [{
                "filename": rel,
                "sha256": sha,
                "size_bytes": size,
                **contents,
            }],
        }
        if error:
            source["contents_error"] = f"{rel}: {error}"  # reported and removed by generate_index.py
        sources.append(source)

    json.dump(sources, sys.stdout, indent=2)
    print()


if __name__ == "__main__":
    main()
