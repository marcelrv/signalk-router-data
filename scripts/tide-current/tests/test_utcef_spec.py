# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""Tests for UTCEF 1.1.0 spec compliance: chart_datum vocabulary and metadata.grid."""

import json
import os
import sys
import zipfile

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
FES_DIR = os.path.join(REPO_ROOT, "scripts", "FES2014")
if FES_DIR not in sys.path:
    sys.path.insert(0, FES_DIR)

VALID_CHART_DATUMS = ("LAT", "MLLW", "MLW", "MLWS", "MLLWS", "MSL", "LOCAL_CD")


def test_committed_height_utcefs_have_explicit_chart_datum():
    """Every committed UTCEF with height stations is 1.1.0+ with a valid explicit chart_datum."""
    height_files = [
        "regions/europe/english_channel.utcef",
        "regions/europe/netherlands.utcef",
        "regions/europe/north_sea.utcef",
    ]
    total_heights = 0
    for rel in height_files:
        path = os.path.join(REPO_ROOT, rel)
        with zipfile.ZipFile(path, "r") as z:
            jname = [n for n in z.namelist() if n.endswith(".json")][0]
            doc = json.loads(z.read(jname))
        assert doc["metadata"]["schema_version"] == "1.1.0", rel
        heights = [
            f for f in doc["dataset"]["features"]
            if f.get("properties", {}).get("prediction_method") == "harmonic_constituents_heights"
        ]
        assert heights, f"{rel} expected height stations"
        for f in heights:
            datum = f["properties"].get("chart_datum")
            assert datum in VALID_CHART_DATUMS, f"{rel} station {f.get('id')}: invalid chart_datum {datum!r}"
            total_heights += 1
    assert total_heights == 7


def test_regions_config_height_stations_declare_chart_datum():
    cfg_path = os.path.join(FES_DIR, "regions_config.json")
    with open(cfg_path, encoding="utf-8") as f:
        cfg = json.load(f)
    heights = [
        s for r in cfg["regions"].values() for s in r.get("stations", [])
        if s.get("prediction_method") == "harmonic_constituents_heights"
    ]
    assert len(heights) == 7
    for s in heights:
        assert s.get("chart_datum") in VALID_CHART_DATUMS


def test_fes_to_utcef_datum_and_grid_helpers():
    pytest.importorskip("numpy")
    pytest.importorskip("netCDF4")
    import fes_to_utcef as ftu

    assert ftu.VALID_CHART_DATUMS == VALID_CHART_DATUMS
    assert ftu.resolve_chart_datum({"id": "S1", "chart_datum": "MLLW"}) == "MLLW"
    with pytest.raises(ValueError, match="missing or unknown chart_datum"):
        ftu.resolve_chart_datum({"id": "S2"})
    with pytest.raises(ValueError, match="missing or unknown chart_datum"):
        ftu.resolve_chart_datum({"id": "S3", "chart_datum": "CD"})

    # Pure single regular grid -> emits metadata.grid
    desc = ftu.build_grid_descriptor(
        [],
        [{"lat_min": 30.0, "lat_max": 31.0, "lon_min": -5.0, "lon_max": -3.0, "step": 0.25}],
    )
    assert desc == {"lon0": -5.0, "lat0": 30.0, "dlon": 0.25, "dlat": 0.25, "nx": 9, "ny": 5}

    # Invalid step or inverted bounds -> raises ValueError
    with pytest.raises(ValueError, match="invalid current_grid"):
        ftu.build_grid_descriptor([], [{"lat_min": 30.0, "lat_max": 31.0, "lon_min": -5.0, "lon_max": -3.0, "step": 0}])
    with pytest.raises(ValueError, match="invalid current_grid"):
        ftu.build_grid_descriptor([], [{"lat_min": 31.0, "lat_max": 30.0, "lon_min": -5.0, "lon_max": -3.0, "step": 0.25}])

    # Step with >4 decimal places would drift from 4-decimal emitted coords -> omit descriptor
    assert ftu.build_grid_descriptor(
        [], [{"lat_min": 54.0, "lat_max": 55.0, "lon_min": 3.0, "lon_max": 4.0, "step": 0.12345}]
    ) is None

    # Multiple overlapping grids -> no single lattice
    assert ftu.build_grid_descriptor(
        [],
        [
            {"lat_min": 51.0, "lat_max": 52.0, "lon_min": 3.0, "lon_max": 4.0, "step": 0.05},
            {"lat_min": 51.0, "lat_max": 52.0, "lon_min": 3.0, "lon_max": 4.0, "step": 0.1},
        ],
    ) is None

    # Named current station + grid -> not a pure lattice
    assert ftu.build_grid_descriptor(
        [{"id": "C1", "prediction_method": "harmonic_constituents_currents"}],
        [{"lat_min": 51.0, "lat_max": 52.0, "lon_min": 3.0, "lon_max": 4.0, "step": 0.1}],
    ) is None

    # Height station + single current grid -> current stations still lie on the lattice
    desc_with_height = ftu.build_grid_descriptor(
        [{"id": "H1", "prediction_method": "harmonic_constituents_heights"}],
        [{"lat_min": 51.0, "lat_max": 52.0, "lon_min": 3.0, "lon_max": 4.0, "step": 0.5}],
    )
    assert desc_with_height == {"lon0": 3.0, "lat0": 51.0, "dlon": 0.5, "dlat": 0.5, "nx": 3, "ny": 3}
