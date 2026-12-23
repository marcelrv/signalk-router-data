# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
"""UTCEF height grids: writing, reading, checking, and the catalog fields."""
import copy
import json
import os
import sys
import zipfile

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "sources")]
import generate_index  # noqa: E402
import height_grid as hg  # noqa: E402
import utcef_regions  # noqa: E402

M2 = np.array([1.2344, 0.0004, 0.5]) * np.exp(-1j * np.radians([359.97, 10.0, 90.0]))


def grid_doc():
    return {
        "metadata": {"schema_version": "1.2.0", "content": "height_grid", "dataset_version": "1",
                     "last_updated": "2026-12-23T00:00:00Z", "title": "T",
                     "region": {"name": "T", "bbox": [4, 52, 5, 53]},
                     "data_sources": [{"name": "S"}], "copyright": "C", "license": "CC-BY-4.0",
                     "vertical": {"chart_datum": "LAT", "datum_method": "official_grid"}},
        "height_grid": {"grid": {"lon0": 4.0, "lat0": 52.0, "dlon": 0.0075, "dlat": 0.0045, "nx": 10, "ny": 10},
                        "i": [0, 1, 9], "j": [0, 0, 9],
                        **hg.encode(np.array([1.0, 1.5, 2.0]), {"M2": M2, "S4": np.full(3, 0.0004 + 0j)}),
                        "flags": [0, 0, 1]}}


@pytest.fixture
def currents(tmp_path):
    path = tmp_path / "x_hd.utcef"
    primary = {"metadata": {"schema_version": "1.0.0", "title": "X", "region": {"name": "X", "bbox": [4, 52, 5, 53]}},
               "dataset": {"type": "FeatureCollection", "features": [
                   {"id": "é", "properties": {"prediction_method": "harmonic_constituents_currents"}}]}}
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("x_hd.json", json.dumps(primary))
    return path


def test_encode_and_decode():
    doc = grid_doc()
    assert hg.problems(doc) == []
    cons = doc["height_grid"]["constituents"]
    assert list(cons) == ["M2"]  # S4 rounds to zero everywhere
    assert cons["M2"] == {"amplitude": [1234, 0, 500], "phase_g": [0, 0, 900]}  # 359.97 -> 0, not 3600
    lon, lat, h0, z = hg.decode(doc)
    assert np.allclose(lon, [4, 4.0075, 4.0675]) and np.allclose(lat, [52, 52, 52.0405])
    assert np.allclose(h0, [1, 1.5, 2]) and np.max(np.abs(z["M2"] - M2)) < 0.0016
    fine = hg.encode(np.zeros(3), {"M2": M2}, "tenths_of_millimeters")
    assert fine["constituents"]["M2"]["amplitude"] == [12344, 4, 5000]
    with pytest.raises(hg.HeightGridError):
        hg.encode(np.array([1.0, np.nan, 1.0]), {"M2": M2})


@pytest.mark.parametrize("change", [
    lambda d: d["metadata"]["vertical"].update(chart_datum="MLWS"),
    lambda d: d["metadata"]["vertical"].update(datum_method="model_mdt"),
    lambda d: d["metadata"]["vertical"].pop("datum_method"),
    lambda d: d["metadata"].pop("vertical"),
    lambda d: d["metadata"].pop("license"),
    lambda d: d["metadata"].update(schema_version="1.1.0"),
    lambda d: d["metadata"].update(schema_version=7),
    lambda d: d["metadata"].update(region="T"),
    lambda d: d["metadata"].update(members=[]),
    lambda d: d["height_grid"]["grid"].update(lat0=89.99),
    lambda d: d["height_grid"]["grid"].update(nx=10 ** 400),
    lambda d: d["height_grid"]["units"].update(phase="degrees"),
    lambda d: d["height_grid"]["units"].pop("height"),
    lambda d: d["height_grid"].update(i=[0, 1]),
    lambda d: d["height_grid"].update(i=[0, 0, 9]),
    lambda d: d["height_grid"].update(i=[0, 1, 10]),
    lambda d: d["height_grid"].update(mean_sea_level=[1000, 1500, None]),
    lambda d: d["height_grid"]["constituents"]["M2"].update(phase_g=[0, 0, 3600]),
    lambda d: d["height_grid"].update(constituents={}),
    lambda d: d["height_grid"].update(datum_source=[0, 0, 0]),
])
def test_invalid_documents_are_found(change):
    doc = grid_doc()
    change(doc)
    assert hg.problems(doc)


def test_datum_sources():
    doc = grid_doc()
    v = doc["metadata"]["vertical"]
    v["datum_sources"] = [{"note": "A", "datum_method": "official_grid"}, {"note": "B", "datum_method": "tide_model_grid"}]
    doc["height_grid"]["datum_source"] = [0, 1, 1]
    assert hg.problems(doc)  # methods differ, so there is no single one
    del v["datum_method"]
    assert hg.problems(doc) == [] and "datum_method" not in hg.summary(doc)
    doc["height_grid"]["datum_source"] = [0, 1, 2]
    assert hg.problems(doc)


def test_add_to_file_keeps_the_currents(currents):
    with zipfile.ZipFile(currents) as z:
        before = hg.read_primary(z)[1]
    assert hg.read(currents) is None
    for _ in range(2):  # the second time replaces the grid
        hg.add_to_file(currents, grid_doc())
        with zipfile.ZipFile(currents) as z:
            assert z.namelist() == ["x_hd.json", "x_hd.heights.json"]
            after = hg.read_primary(z)[1]
        assert after["dataset"] == before["dataset"]
        assert after["metadata"]["schema_version"] == "1.2.0" and len(after["metadata"]["members"]) == 1
        assert after["metadata"]["members"][0]["summary"] == {
            "chart_datum": "LAT", "datum_method": "official_grid", "nodes": 3, "bbox": [4.0, 52.0, 4.0675, 52.0405]}
        assert hg.read(currents) == grid_doc()
    bad = grid_doc()
    bad["height_grid"]["i"] = [0]
    with pytest.raises(hg.HeightGridError):
        hg.add_to_file(currents, bad)
    assert hg.read(currents) == grid_doc() and len(os.listdir(currents.parent)) == 1


def rewrite(path, change):
    """Change the member entry of the primary member."""
    with zipfile.ZipFile(path) as z:
        data = {n: z.read(n) for n in z.namelist()}
    primary = json.loads(data["x_hd.json"])
    change(primary["metadata"]["members"])
    data["x_hd.json"] = json.dumps(primary).encode()
    with zipfile.ZipFile(path, "w") as z:
        for n, d in data.items():
            z.writestr(n, d)


@pytest.mark.parametrize("change", [
    lambda m: m[0].update(sha256="0" * 64),
    lambda m: m[0].update(size_bytes=1),
    lambda m: m[0].update(name="../x_hd.heights.json"),
    lambda m: m[0].update(name="other.json"),
    lambda m: m[0].pop("summary"),
    lambda m: m[0]["summary"].update(nodes=4),
    lambda m: m[0]["summary"].update(chart_datum="MSL"),
    lambda m: m[0]["summary"].update(bbox=[4.0, 52.0, 4.05, 52.0405]),
    lambda m: m[0]["summary"].update(bbox=[3.9, 52.0, 4.0675, 52.0405]),
    lambda m: m.append(copy.deepcopy(m[0])),
])
def test_a_bad_member_costs_only_the_height_fields(currents, change):
    hg.add_to_file(currents, grid_doc())
    meta, fields, error = utcef_regions.read_file(str(currents))
    assert error is None
    assert fields == {"contents": ["currents", "water_level"], "vertical_datum": "lat", "datum_method": "official_grid"}
    rewrite(currents, change)
    with pytest.raises(hg.HeightGridError):
        hg.read(currents)
    meta, fields, error = utcef_regions.read_file(str(currents))
    assert meta["title"] == "X" and fields == {} and error


def test_a_damaged_member_does_not_stop_the_collector(currents):
    hg.add_to_file(currents, grid_doc())
    with zipfile.ZipFile(currents) as z:
        info = z.getinfo("x_hd.heights.json")
    data = bytearray(currents.read_bytes())
    start = info.header_offset + 30 + len(info.filename)
    data[start:start + 20] = b"\xff" * 20
    currents.write_bytes(data)
    meta, fields, error = utcef_regions.read_file(str(currents))
    assert meta["title"] == "X" and fields == {} and error


def test_a_heights_only_file(tmp_path):
    path = tmp_path / "h.utcef"
    doc = {**grid_doc(), "dataset": {"type": "FeatureCollection", "features": []}}
    for ok in (True, False):
        with zipfile.ZipFile(path, "w") as z:
            z.writestr("h.json", json.dumps(doc))
        meta, fields, error = utcef_regions.read_file(str(path))
        assert (error is None) == ok and fields.get("contents") == (["water_level"] if ok else None)
        doc.pop("dataset", None)


def test_catalog_version_follows_the_contents():
    def index(entry):
        return generate_index.build_index([{"id": "a", "type": "utcef", "update_check": {}, "files": [entry]}], "now")[0]
    assert index({"filename": "a"})["catalog_schema_version"] == "1.1.0"
    assert index({"filename": "a", "contents": ["currents", "water_level"]})["catalog_schema_version"] == "1.2.0"


def test_index_reports_the_error_and_keeps_the_source():
    source = {"id": "utcef_x", "type": "utcef", "name": "X", "description": "", "source": "s", "url": "u",
              "region": {"boundary_geometry": {}, "bounding_box": {}}, "update_check": {"method": "sha256"},
              "files": [{"filename": "x.utcef"}], "contents_error": "x.utcef: height grid: bad"}
    accepted, errors = generate_index.accept_fragments([source], "utcef_regions.py")
    assert len(accepted) == 1 and "contents_error" not in accepted[0]
    assert errors == ["utcef_regions.py: x.utcef: height grid: bad"]


def test_the_region_files_go_into_the_index(capsys):
    """What the index workflow does on main, before the merge: one bad file stops the index."""
    utcef_regions.main()
    accepted, errors = generate_index.accept_fragments(json.loads(capsys.readouterr().out), "utcef_regions.py")
    assert errors == [] and len(accepted) > 0
