# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""LAT separation grids: the committed list, the catalog source and the water-level
files' datum_conversions it gives, the MSL-LAT surface and the grid maths."""

import copy
import hashlib
import importlib
import json
import os
import re
import sys

import pytest

import datum_separation as ds
import generate_datum_separation as gds
import generate_index as gi
from datum_vocab import DATUM_TAGS

HERE = os.path.dirname(os.path.abspath(__file__))
TC = os.path.abspath(os.path.join(HERE, ".."))
SOURCES_DIR = os.path.join(TC, "sources")
if SOURCES_DIR not in sys.path:
    sys.path.insert(0, SOURCES_DIR)

SURFACE = os.path.abspath(os.path.join(TC, "..", "..", "datums", "msl-lat.gz"))
# Collectors whose water levels have a separation grid for every region
# (cmems_med: for the regions of generate_datum_separation.ONLY_REGIONS).
WITH_GRIDS = {"cmems_bal": "model_native", "cmems_ibi": "model_native", "cmems_med": "model_native",
              "cmems_nws": "model_native", "norkyst": "model_native",
              "noaa_stofs": "msl", "rws_dcsm": "model_native"}


def collector_output(name, capsys):
    importlib.import_module(name).main()
    return json.loads(capsys.readouterr().out)


def manifest():
    return ds.load()


# --- the committed list -----------------------------------------------------------

def test_committed_grids_are_well_formed():
    grids = manifest()["grids"]
    assert grids
    keys = [(g["currents_source_id"], g["region_id"], g["from_datum"]) for g in grids]
    assert len(keys) == len(set(keys))
    for g in grids:
        offsets = g["currents_source_id"] in gds.GAUGE_OFFSETS
        native = g["currents_source_id"] in gds.NATIVE_MEANS
        to_datum, method = (gds.target_of(g["currents_source_id"]) if offsets
                            else ("lat", "official_grid") if native else ("lat", "tide_model_grid"))
        assert g["to_datum"] == to_datum
        assert g["datum_method"] == method
        assert g["filename"] == (f"{g['region_id']}_sep_{DATUM_TAGS[g['from_datum']]}_"
                                 f"{DATUM_TAGS[to_datum]}_{g['sha256'][:12]}.grb2")
        assert re.fullmatch(r"[0-9a-f]{64}", g["sha256"]) and g["size_bytes"] > 0
        b = g["bounds"]
        assert -90 <= b["min_lat"] < b["max_lat"] <= 90 and -180 <= b["min_lon"] < b["max_lon"] <= 180
        if offsets:
            # an official surface plus gauge offsets: no MDT, and the list names
            # the exact offsets file the grid was built from
            _, path, table = gds.offsets_table(g["currents_source_id"])
            with open(path, "rb") as f:
                want = {"file": os.path.basename(path), "sha256": hashlib.sha256(f.read()).hexdigest()}
            if g["currents_source_id"] in gds.OFFSETS_MAX_AGE_DAYS:  # its validated status lapses with the table
                want["window_end"] = table["window"]["end"]
            assert g["gauge_offsets"] == want
            if gds.GAUGE_OFFSETS[g["currents_source_id"]][0] is None:  # one table for all regions
                own = [x for x in table["gauges"] if g["region_id"] in x["regions"]]
            else:
                own = table["regions"][g["region_id"]]["gauges"]
            assert g["mdt"] is None and len(own) >= 3
        elif native:
            # the official surface minus this repository's pinned model mean
            layer, _, pin = gds.native_mean_pin(g["currents_source_id"])
            assert g["mdt"] is None and g["from_datum"] == "model_native"
            assert g["model_mean"] == gds.mean_pin_ref(g["currents_source_id"], pin, layer)
        elif g["currents_source_id"] in gds.CMEMS_MEAN:
            # a model mean in place of the MDT, the exact pinned months
            assert g["mdt"] is None and g["from_datum"] == "model_native"
            assert g["model_mean"] == gds.mean_ref(gds.CMEMS_MEAN[g["currents_source_id"]])
        else:
            # a model level needs the model's MDT, a level about MSL does not
            assert "model_mean" not in g
            assert (g["mdt"] is not None) == (g["from_datum"] == "model_native")


@pytest.mark.parametrize("name", sorted(WITH_GRIDS))
def test_every_waterlevel_file_points_at_its_grid(name, capsys):
    cur, wl = collector_output(name, capsys)
    grids = {(g["currents_source_id"], g["region_id"]): g for g in manifest()["grids"]}
    only = gds.ONLY_REGIONS.get(cur["id"])
    for f in wl["files"]:
        if only is not None and f["region_id"] not in only:
            # a region left out has no grid and no pointer to one
            assert (cur["id"], f["region_id"]) not in grids and "datum_conversions" not in f
            continue
        g = grids[(cur["id"], f["region_id"])]
        assert g["from_datum"] == WITH_GRIDS[name]
        assert f["datum_conversions"] == [
            {"to_datum": g["to_datum"], "source_id": ds.SEPARATION_SOURCES[g["to_datum"]]["id"],
             "region_id": f["region_id"]}]
    seps = [ds.source(to_datum=t) for t in ds.SEPARATION_SOURCES]
    assert gi.check_cross_source([cur, wl, *seps]) == ([cur, wl, *seps], [])


def test_no_grid_without_its_waterlevel_file(capsys):
    emitted = set()
    for name in WITH_GRIDS:
        cur, wl = collector_output(name, capsys)
        emitted |= {(cur["id"], f["region_id"], f["vertical_datum"]) for f in wl["files"]}
    for g in manifest()["grids"]:
        assert (g["currents_source_id"], g["region_id"], g["from_datum"]) in emitted


# --- conversions and the catalog source -------------------------------------------

def test_conversions_need_source_region_and_datum():
    m = {"grids": [{"currents_source_id": "s", "region_id": "r", "from_datum": "msl",
                    "to_datum": "lat"}]}
    assert ds.conversions_for("s", "r", "msl", m) == [
        {"to_datum": "lat", "source_id": ds.SOURCE_ID, "region_id": "r"}]
    assert ds.conversions_for("other", "r", "msl", m) == []
    assert ds.conversions_for("s", "r2", "msl", m) == []
    assert ds.conversions_for("s", "r", "model_native", m) == []


def test_source_validates_and_credits_its_inputs():
    src = ds.source()
    assert gi.validate_source(src, "lat_separation") == []
    assert src["type"] == gi.SEPARATION_TYPE and src["update_check"]["method"] == "sha256"
    assert len(src["files"]) == len([g for g in manifest()["grids"] if g["to_datum"] == "lat"])
    for f in src["files"]:
        assert f["url"] == f"{ds.RELEASE_BASE}/{f['filename']}"
    assert manifest()["surface_attribution"] in src["description"]
    assert "Generated using E.U. Copernicus Marine Service Information" in src["description"]
    for doi in ds._CMEMS_DOI.values():
        assert doi in src["description"]


def test_cmems_credit_only_with_a_cmems_grid():
    m = copy.deepcopy(manifest())
    m["grids"] = [g for g in m["grids"] if g["currents_source_id"] == "noaa_stofs"]
    src = ds.source(m)
    assert "Copernicus" not in src["description"]
    assert gi.validate_source(src, "t") == []


def test_no_source_without_grids(tmp_path, capsys, monkeypatch):
    assert ds.load(str(tmp_path / "missing.json")) == {"grids": []}
    assert ds.source({"grids": []}) is None
    monkeypatch.setattr(ds, "MANIFEST", str(tmp_path / "missing.json"))
    assert collector_output("lat_separation", capsys) == []


def test_publish_off_drops_source_and_pointers_together(capsys, monkeypatch):
    monkeypatch.setattr(ds, "PUBLISH_TO_CATALOG", False)
    assert collector_output("lat_separation", capsys) == []
    cur, wl = collector_output("cmems_ibi", capsys)
    assert all("datum_conversions" not in f for f in wl["files"])
    assert gi.check_cross_source([cur, wl]) == ([cur, wl], [])


@pytest.mark.parametrize("released", [None, "0"])
def test_unreleased_drops_source_and_pointers_together(released, capsys, monkeypatch):
    if released is None:
        monkeypatch.delenv(ds.RELEASED_ENV, raising=False)
    else:
        monkeypatch.setenv(ds.RELEASED_ENV, released)
    assert collector_output("lat_separation", capsys) == []
    _, wl = collector_output("cmems_ibi", capsys)
    assert all("datum_conversions" not in f for f in wl["files"])


def test_each_target_datum_is_released_on_its_own(capsys, monkeypatch):
    # BAL grids missing on the release must not take the LAT ones out
    monkeypatch.setenv("BSCD2000_SEPARATION_RELEASED", "0")
    assert collector_output("bscd2000_separation", capsys) == []
    assert collector_output("lat_separation", capsys) != []
    _, wl = collector_output("cmems_ibi", capsys)
    assert all(f.get("datum_conversions") for f in wl["files"] if f["region_id"].startswith("ibi_"))
    assert not ds.conversions_for("cmems_bal", "bal_kattegat", "model_native")
    assert ds.conversions_for("cmems_ibi", wl["files"][0]["region_id"], "model_native")


def test_missing_per_target_datum():
    grids = manifest()["grids"]
    lat = [g["filename"] for g in grids if g["to_datum"] == "lat"]
    bal = [g["filename"] for g in grids if g["to_datum"] == "bscd2000"]
    assert ds.missing(lat, to_datum="lat") == []
    assert ds.missing(lat, to_datum="bscd2000") == bal
    assert ds.missing(lat) == bal


def test_missing_names_the_grids_not_released():
    names = [g["filename"] for g in manifest()["grids"]]
    assert ds.missing(names) == []
    assert ds.missing(names[1:] + ["other.grb2"]) == names[:1]
    assert ds.missing([]) == names


def test_source_datum_validated_matches_report():
    src = ds.source()
    report = ds.load_validation()
    regions = report.get("regions") or {}
    assert regions
    for f in src["files"]:
        assert isinstance(f["datum_validated"], bool)
        reg = regions.get(f["region_id"])
        expected = (isinstance(reg, dict)
                    and reg.get("verdict") == "pass"
                    and reg.get("sha256") == f["sha256"])
        assert f["datum_validated"] is expected, f["region_id"]


def test_datum_validated_requires_matching_sha256():
    g = copy.deepcopy([x for x in manifest()["grids"] if x["to_datum"] == "lat"][0])
    rid, sha = g["region_id"], g["sha256"]
    assert ds.is_validated(g, {"regions": {rid: {"verdict": "pass", "sha256": sha}}}) is True
    assert ds.is_validated(g, {"regions": {rid: {"verdict": "pass", "sha256": "0" * 64}}}) is False
    assert ds.is_validated(g, {"regions": {rid: {"verdict": "pass"}}}) is False
    assert ds.is_validated(g, {"regions": {rid: {"verdict": "fail", "sha256": sha}}}) is False
    assert ds.is_validated(g, {"regions": {rid: {"verdict": "too few gauges (1 of 2)", "sha256": sha}}}) is False
    assert ds.is_validated(g, {"regions": {}}) is False
    src = ds.source(validation={"regions": {}})
    assert all(f["datum_validated"] is False for f in src["files"])


# --- the MSL-LAT surface -----------------------------------------------------------

@pytest.mark.parametrize("lat,lon,expected", [
    (-22.27, 166.44, 0.96),    # Noumea (Shom RAM)
    (48.38, -4.49, 4.10),      # Brest (Shom BathyElli)
    (43.37, -8.40, 1.82),      # A Coruna
])
def test_surface_values(lat, lon, expected):
    np = pytest.importorskip("numpy")
    import msl_lat_surface
    _, grids = msl_lat_surface.read(SURFACE)
    got = msl_lat_surface.separation(grids, np.array([lat]), np.array([lon]))[0]
    assert got == pytest.approx(expected, abs=0.05)


def test_fallback_takes_the_nearest_corner_of_the_whole_window():
    np = pytest.importorskip("numpy")
    import msl_lat_surface
    grid = {"lat0": 0.0, "lon0": 0.0, "di": 1.0, "dj": 1.0, "ni": 10, "nj": 10}
    values = np.full((10, 10), np.nan)
    # query at x=4.9, y=4.0, its corners empty: (3, 6) in the inner ring is
    # 2.76 cells away, (7, 4) in the outer ring only 2.1
    values[6, 3] = 1.0
    values[4, 7] = 2.0
    got = msl_lat_surface._sample_grid(grid, values, np.array([4.0]), np.array([4.9]))
    assert got[0] == 2.0


def test_surface_has_no_value_inland():
    np = pytest.importorskip("numpy")
    import msl_lat_surface
    _, grids = msl_lat_surface.read(SURFACE)
    assert np.isnan(msl_lat_surface.separation(grids, np.array([23.0]), np.array([10.0]))[0])


def test_surface_rejects_other_files(tmp_path):
    pytest.importorskip("numpy")
    import gzip

    import msl_lat_surface
    p = tmp_path / "x.gz"
    p.write_bytes(gzip.compress(b"NOTMSLLAT" + b"\0" * 64))
    with pytest.raises(ValueError):
        msl_lat_surface.read(str(p))


# --- the grids ---------------------------------------------------------------------

def test_separation_subtracts_the_mdt():
    np = pytest.importorskip("numpy")
    pytest.importorskip("eccodes")
    pytest.importorskip("xarray")
    import generate_datum_separation as gds
    import msl_lat_surface
    _, grids = msl_lat_surface.read(SURFACE)
    lats, lons = np.array([[48.38]]), np.array([[-4.49]])
    s = gds.separation_grid(lats, lons, grids)
    # level_lat = zos + (MSL-LAT - MDT): zos 0.3 on an MDT of -0.4 is 0.7 above MSL
    assert gds.separation_grid(lats, lons, grids, np.array([[-0.4]]))[0, 0] == \
        pytest.approx(s[0, 0] + 0.4)


def test_mdt_at_picks_the_cell_and_leaves_outside_out(tmp_path):
    np = pytest.importorskip("numpy")
    xr = pytest.importorskip("xarray")
    pytest.importorskip("eccodes")
    import generate_datum_separation as gds
    # north-to-south rows, as some static files have them
    lat = np.array([45.0, 44.5, 44.0])
    lon = np.array([-5.0, -4.5, -4.0])
    mdt = np.arange(9, dtype=np.float32).reshape(3, 3)
    mdt[0, 0] = np.nan
    path = tmp_path / "mdt.nc"
    xr.Dataset({"mdt": (("latitude", "longitude"), mdt)},
               coords={"latitude": lat, "longitude": lon}).to_netcdf(path)
    got = gds.mdt_at(str(path), np.array([44.1, 44.9, 44.6, 40.0]),
                     np.array([-4.1, -4.9, -4.4, -4.5]))
    assert got[0] == 8 and np.isnan(got[1]) and got[2] == 4 and np.isnan(got[3])


def test_grid_round_trip_is_reproducible(tmp_path):
    np = pytest.importorskip("numpy")
    pytest.importorskip("eccodes")
    pytest.importorskip("xarray")
    import generate_datum_separation as gds
    grid = {"lat0": 40.0, "lon0": 350.5, "inc_lat": 0.5, "inc_lon": 0.25, "ni": 4, "nj": 3}
    sep = np.array([[1.0, 2.0, np.nan, 0.5], [1.5, -0.25, 3.0, 4.0], [2.25, 1.0, 1.0, np.nan]])
    a, b = tmp_path / "a.grb2", tmp_path / "b.grb2"
    gds.write_grid(str(a), grid, sep)
    gds.write_grid(str(b), grid, sep)
    assert a.read_bytes() == b.read_bytes()
    g2, lats, lons, valid = gds.read_grid(str(a))
    assert {k: g2[k] for k in ("ni", "nj")} == {"ni": 4, "nj": 3}
    assert lons[0, 0] == pytest.approx(-9.5) and lats[2, 0] == pytest.approx(41.0)
    assert (valid == np.isfinite(sep)).all()


def test_compare_names_every_difference(tmp_path):
    pytest.importorskip("numpy")
    pytest.importorskip("eccodes")
    pytest.importorskip("xarray")
    import generate_datum_separation as gds

    def grid(rid, sha):
        return {"region_id": rid, "from_datum": "msl", "filename": f"{rid}_{sha}", "sha256": sha}

    old = {"surface_attribution": "A", "grids": [grid("a", "1"), grid("b", "2")]}
    new = {"surface_attribution": "A", "grids": [grid("a", "9"), grid("c", "3")]}
    p = tmp_path / "m.json"
    p.write_text(json.dumps(old))
    diffs = gds.compare(new, str(p))
    assert len(diffs) == 3 and {d.split(" ")[0] for d in diffs} == {"a", "b", "c"}
    assert gds.compare(old, str(p)) == []
    # a build of some regions is compared with their grids only
    assert gds.compare({"surface_attribution": "A", "grids": [grid("a", "1")]}, str(p), {"a"}) == []


def test_version_problems_need_the_same_version_everywhere():
    pytest.importorskip("numpy")
    pytest.importorskip("eccodes")
    pytest.importorskip("xarray")
    import generate_datum_separation as gds
    m = {"static": "x_static", "version": "202511", "water_level": "x-ssh_2D_PT1H-m"}

    def listing(*names):
        return [f"native/P/{n}/" for n in names]

    ok = listing("x_static_202311", "x_static_202511", "x-ssh_2D_PT1H-m_202511", "other_202611")
    assert gds.version_problems(m, ok) == []
    assert len(gds.version_problems(m, ok + listing("x_static_202611"))) == 1
    assert len(gds.version_problems(m, ok + listing("x-ssh_2D_PT1H-m_202611"))) == 1
    assert len(gds.version_problems(m, listing("x_static_202511"))) == 1
    assert all(gds.mdt_url(c).endswith(c["file"]) for c in gds.CMEMS_MDT.values())


# --- DCSM: official surface plus gauge offsets --------------------------------------

def test_dcsm_note_only_with_a_gauge_offset_grid():
    grids = manifest()["grids"]
    with_dcsm = ds.source({**manifest(), "grids": grids}, validation={"regions": {}})
    without = ds.source({**manifest(), "grids": [g for g in grids if not g.get("gauge_offsets")]},
                        validation={"regions": {}})
    assert ds.DCSM_NOTE in with_dcsm["description"]
    assert ds.DCSM_NOTE not in without["description"]


def test_idw_reproduces_a_constant_and_leans_to_the_nearest():
    import numpy as np
    gx, gy = np.array([0.0, 10_000.0, 0.0]), np.array([0.0, 0.0, 10_000.0])
    assert np.allclose(gds.idw(gx, gy, [0.2, 0.2, 0.2], [5000.0, -3000.0], [1.0, 9000.0]), 0.2)
    v = gds.idw(gx, gy, [0.0, 1.0, 1.0], [100.0], [100.0])[0]
    assert 0.0 <= v < 0.1  # within the 1 km floor of the first gauge, which dominates
    # all nodes in one call or in pieces give the same
    q = np.linspace(-5000, 15000, 200_001)
    assert np.allclose(gds.idw(gx, gy, [0.0, 1.0, 2.0], q, q * 0.5)[::50_000],
                       [gds.idw(gx, gy, [0.0, 1.0, 2.0], [x], [x * 0.5])[0] for x in q[::50_000]])


def test_gauge_offset_grid_is_the_surface_plus_the_offsets_and_clipped():
    import numpy as np
    import msl_lat_surface
    _, surface = msl_lat_surface.read(SURFACE)
    # a row across the Ems: Dutch side inside NLLAT2018, the German side not
    lats = np.full((1, 3), 53.30)
    lons = np.array([[6.80, 7.00, 7.30]])
    names = msl_lat_surface.source_names(surface, lats.ravel(), lons.ravel())
    table = {"regions": {"r": {"gauges": [{"lat": 53.3, "lon": 6.9, "offset_m": -0.1},
                                          {"lat": 53.4, "lon": 6.9, "offset_m": -0.1},
                                          {"lat": 53.4, "lon": 6.8, "offset_m": -0.1}]}}}
    sep = gds.gauge_offset_grid(lats, lons, surface, "netherlands", table, "r")
    inside = names == "netherlands"
    assert inside.any() and not inside.all()
    base = msl_lat_surface.separation(surface, lats.ravel()[inside], lons.ravel()[inside])
    assert np.allclose(sep.ravel()[inside], base - 0.1)
    assert np.isnan(sep.ravel()[~inside]).all()
    with pytest.raises(ValueError):
        gds.gauge_offset_grid(lats, lons, surface, "netherlands",
                              {"regions": {"r": {"gauges": table["regions"]["r"]["gauges"][:2]}}}, "r")


def test_no_separation_in_the_inner_ems_dollard():
    import numpy as np
    import msl_lat_surface
    _, surface = msl_lat_surface.read(SURFACE)
    # Delfzijl and the Dollard, both inside NLLAT2018; the Dollard is cut out
    lats, lons = np.array([[53.328, 53.27]]), np.array([[6.931, 7.10]])
    assert (msl_lat_surface.source_names(surface, lats.ravel(), lons.ravel()) == "netherlands").all()
    table = {"regions": {"dcsm_wadden": {"gauges": [{"lat": 53.3, "lon": 6.9, "offset_m": -0.1},
                                                    {"lat": 53.4, "lon": 6.9, "offset_m": -0.1},
                                                    {"lat": 53.4, "lon": 6.8, "offset_m": -0.1}]}}}
    sep = gds.gauge_offset_grid(lats, lons, surface, "netherlands", table, "dcsm_wadden")
    assert np.isfinite(sep[0, 0]) and np.isnan(sep[0, 1])


def test_no_separation_behind_the_haringvliet_sluices():
    import numpy as np
    import msl_lat_surface
    _, surface = msl_lat_surface.read(SURFACE)
    # seaward of the dam, Haringvliet, Hollandsch Diep, the tidal Spui, and a
    # lake node as eccodes gives it (meant at 51.8325 N 4.05 E, on two box edges)
    lats = np.array([[51.860, 51.780, 51.700, 51.850, 51.83249999999943]])
    lons = np.array([[4.000, 4.190, 4.400, 4.380, 4.049999999999951]])
    assert (msl_lat_surface.source_names(surface, lats.ravel(), lons.ravel()) == "netherlands").all()
    table = {"regions": {"dcsm_delta": {"gauges": [{"lat": 51.6, "lon": 3.7, "offset_m": -0.1},
                                                   {"lat": 51.5, "lon": 4.0, "offset_m": -0.1},
                                                   {"lat": 51.98, "lon": 4.12, "offset_m": -0.1}]}}}
    sep = gds.gauge_offset_grid(lats, lons, surface, "netherlands", table, "dcsm_delta")
    assert list(np.isfinite(sep[0])) == [True, False, False, True, False]


def test_offset_grid_needs_as_many_gauges_as_the_validation():
    import validate_datum
    assert gds.MIN_OFFSET_GAUGES == validate_datum.MIN_GAUGES


# --- CMEMS MED: model mean in place of the MDT (#52) -------------------------------

def _month_file(path, values, lat=(44.0, 44.5), lon=(8.0, 8.5)):
    import numpy as np
    import xarray as xr
    xr.Dataset({"zos": (("time", "latitude", "longitude"), np.asarray(values, np.float32)[None])},
               coords={"time": [0], "latitude": list(lat), "longitude": list(lon)}).to_netcdf(path)
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def _mean_pin(tmp_path, monkeypatch, months):
    """A CMEMS_MEAN-like pin over local files: download() copies from tmp_path/src."""
    import shutil
    src = tmp_path / "src"
    src.mkdir(exist_ok=True)
    pins = []
    for name, values, *grid in months:
        pins.append((name, _month_file(str(src / name), values, *grid)))
    monkeypatch.setattr(gds, "download", lambda url, path: shutil.copy(src / url.rsplit("/", 1)[-1], path))
    return {"bucket": "b", "product": "P", "dataset": "d_P1M-m", "version": "202611",
            "variable": "zos", "water_level": "d_PT1H-m", "months": pins}


def test_model_mean_averages_the_pinned_months(tmp_path, monkeypatch):
    import numpy as np
    nan = float("nan")
    m = _mean_pin(tmp_path, monkeypatch, [("202411_a.nc", [[0.1, 0.2], [nan, 0.4]]),
                                          ("202412_b.nc", [[0.3, 0.2], [0.5, 0.0]])])
    work = tmp_path / "work"
    work.mkdir()
    path = gds.model_mean(m, str(work))
    got = gds.mdt_at(path, np.array([44.0, 44.0, 44.5, 44.5]), np.array([8.0, 8.5, 8.0, 8.5]))
    # a cell without a value in any month gets none
    assert np.allclose(got[[0, 1, 3]], [0.2, 0.2, 0.2]) and np.isnan(got[2])
    # the downloaded months are not kept
    assert sorted(os.listdir(work)) == [os.path.basename(path)]


def test_model_mean_refuses_a_changed_file_or_grid(tmp_path, monkeypatch):
    m = _mean_pin(tmp_path, monkeypatch, [("202411_a.nc", [[0.1, 0.2], [0.3, 0.4]])])
    m["months"] = [("202411_a.nc", "0" * 64)]
    (tmp_path / "w1").mkdir()
    with pytest.raises(ValueError, match="sha256"):
        gds.model_mean(m, str(tmp_path / "w1"))
    m = _mean_pin(tmp_path, monkeypatch, [("202411_a.nc", [[0.1, 0.2], [0.3, 0.4]]),
                                          ("202412_b.nc", [[0.1, 0.2], [0.3, 0.4]], (44.0, 44.6))])
    (tmp_path / "w2").mkdir()
    with pytest.raises(ValueError, match="grid differs"):
        gds.model_mean(m, str(tmp_path / "w2"))


def test_mean_ref_names_the_months_and_changes_with_any_pin():
    m = gds.CMEMS_MEAN["cmems_med"]
    ref = gds.mean_ref(m)
    assert ref["months"] == len(m["months"]) == 24
    assert (ref["first_month"], ref["last_month"]) == ("202411", "202610")
    assert ref["dataset"] == f"{m['dataset']}_{m['version']}"
    names = [name for name, _ in m["months"]]
    assert len(set(names)) == 24 and all(re.fullmatch(r"\d{8}_m-.*\.nc", n) for n in names)
    assert all(re.fullmatch(r"[0-9a-f]{64}", sha) for _, sha in m["months"])
    changed = {**m, "months": [(m["months"][0][0], "f" * 64)] + m["months"][1:]}
    assert gds.mean_ref(changed)["sha256"] != ref["sha256"]
    assert gds.mean_url(m, names[0]).endswith(f"/{m['dataset']}_{m['version']}/{names[0][:4]}/{names[0]}")
    # the water level the validation reads is the version the mean was made for
    assert gds.cmems_pin("cmems_med") is m and gds.cmems_pin("cmems_ibi") is gds.CMEMS_MDT["cmems_ibi"]


def test_version_problems_of_a_mean_pin():
    m = {"dataset": "x_P1M-m", "version": "202611", "water_level": "x_PT1H-m"}

    def listing(*names):
        return [f"native/P/{n}/" for n in names]

    ok = listing("x_P1M-m_202511", "x_P1M-m_202611", "x_PT1H-m_202611")
    assert gds.version_problems(m, ok) == []
    assert len(gds.version_problems(m, ok + listing("x_P1M-m_202711"))) == 1
    assert len(gds.version_problems(m, ok + listing("x_PT1H-m_202711"))) == 1


def test_only_listed_med_regions_get_a_grid(capsys):
    import cmems_med
    todo = {rid for _, src, _, rid, _ in gds.regions_to_do() if src == "cmems_med"}
    assert todo == gds.ONLY_REGIONS["cmems_med"] and todo < set(cmems_med.REGIONS)
    assert "not in ONLY_REGIONS" in capsys.readouterr().err


def test_med_grids_credit_the_med_product():
    text = ds.source(validation={"regions": {}})["description"]
    assert "https://doi.org/10.48670/mds-00359" in text
    mdt, mean = text.split("Model mean level")
    assert "mds-00359" not in mdt and "mds-00359" in mean  # credited for the mean, not an MDT
    assert "(CMEMS MED, 2024-11 to 2026-10)" in mean


def test_build_region_takes_the_model_mean_for_med(tmp_path, monkeypatch):
    import numpy as np
    m = _mean_pin(tmp_path, monkeypatch, [("202411_a.nc", [[0.1, 0.2], [0.3, 0.4]]),
                                          ("202412_b.nc", [[0.3, 0.4], [0.5, 0.6]])])
    monkeypatch.setitem(gds.CMEMS_MEAN, "cmems_med", m)
    copied = gds.download
    monkeypatch.setattr(gds, "download", lambda url, path: None if url.endswith(".grb2") else copied(url, path))
    lats, lons = np.array([[44.0, 44.0], [44.5, 44.5]]), np.array([[8.0, 8.5], [8.0, 8.5]])
    grid = {"lat0": 44.0, "lon0": 8.0, "inc_lat": 0.5, "inc_lon": 0.5, "ni": 2, "nj": 2}
    monkeypatch.setattr(gds, "read_grid", lambda path: (grid, lats, lons, np.ones((2, 2), bool)))
    monkeypatch.setattr(gds, "separation_grid", lambda la, lo, surface, mdt=None: 1.0 - mdt)
    out, work = tmp_path / "out", tmp_path / "work"
    out.mkdir()
    work.mkdir()
    import cmems_med
    cache = {}
    entry = gds.build_region(cmems_med, "cmems_med", None, "med_gulf_lion",
                             {"vertical_datum": "model_native"}, None, str(out), str(work), cache)
    assert entry["mdt"] is None and entry["model_mean"] == gds.mean_ref(m)
    assert entry["datum_method"] == "tide_model_grid" and entry["from_datum"] == "model_native"
    assert set(cache) == {"cmems_med"}  # the mean is made once per source
    _, _, values = __import__("validate_datum").read_separation(str(out / entry["filename"]))
    # separation = 1.0 - mean: means 0.2, 0.3 / 0.4, 0.5
    assert np.allclose(values, [[0.8, 0.7], [0.6, 0.5]], atol=0.01)


def test_only_regions_are_those_that_passed_the_gauge_check():
    # A source with ONLY_REGIONS lists the regions whose grid passed: each of its
    # committed grids is validated, for that exact grid.
    report = ds.load_validation()
    for g in manifest()["grids"]:
        if g["currents_source_id"] in gds.ONLY_REGIONS:
            assert g["region_id"] in gds.ONLY_REGIONS[g["currents_source_id"]]
            assert ds.is_validated(g, report), g["region_id"]


def test_download_retries_but_not_a_missing_file(tmp_path, monkeypatch):
    import urllib.error
    calls = []

    def flaky(url, path):
        calls.append(url)
        if len(calls) < 3:
            raise urllib.error.URLError("reset")
        return path

    monkeypatch.setattr(gds, "_download_once", flaky)
    monkeypatch.setattr(gds.time, "sleep", lambda s: None)
    assert gds.download("u", "p") == "p" and len(calls) == 3

    def gone(url, path):
        calls.append(url)
        raise urllib.error.HTTPError(url, 404, "Not Found", None, None)

    calls.clear()
    monkeypatch.setattr(gds, "_download_once", gone)
    with pytest.raises(urllib.error.HTTPError):
        gds.download("u", "p")
    assert len(calls) == 1

    def refused(url, path):
        calls.append(url)
        raise urllib.error.HTTPError(url, 403, "Forbidden", None, None)

    calls.clear()
    monkeypatch.setattr(gds, "_download_once", refused)
    with pytest.raises(urllib.error.HTTPError):
        gds.download("u", "p")
    assert len(calls) == 1


def test_a_short_download_is_an_error(tmp_path, monkeypatch):
    import http.client
    import io

    class Resp(io.BytesIO):
        headers = {"Content-Length": "6"}

    monkeypatch.setattr(gds.urllib.request, "urlopen", lambda req, timeout: Resp(b"abc"))
    with pytest.raises(http.client.IncompleteRead):
        gds._download_once("http://u", str(tmp_path / "f"))
    Resp.headers = {"Content-Length": "3"}
    gds._download_once("http://u", str(tmp_path / "f"))
    assert (tmp_path / "f").read_bytes() == b"abc"


def test_a_failed_model_mean_is_not_fetched_again(tmp_path, monkeypatch):
    import numpy as np
    import cmems_med
    calls = []

    def broken(m, work_dir):
        calls.append(1)
        raise ValueError("sha256 mismatch")

    monkeypatch.setattr(gds, "model_mean", broken)
    monkeypatch.setattr(gds, "download", lambda url, path: None)
    grid = {"lat0": 44.0, "lon0": 8.0, "inc_lat": 0.5, "inc_lon": 0.5, "ni": 1, "nj": 1}
    monkeypatch.setattr(gds, "read_grid", lambda path: (grid, np.array([[44.0]]), np.array([[8.0]]),
                                                        np.ones((1, 1), bool)))
    cache = {}
    for rid in ("med_gulf_lion", "med_tyrrhenian"):
        with pytest.raises(ValueError, match="sha256"):
            gds.build_region(cmems_med, "cmems_med", None, rid, {"vertical_datum": "model_native"},
                             None, str(tmp_path), str(tmp_path), cache)
    assert len(calls) == 1


def test_the_index_workflow_checks_every_target_datum():
    # the workflow sets <DATUM>_SEPARATION_RELEASED for each datum it loops over
    wf = os.path.join(os.path.dirname(__file__), "..", "..", "..", ".github", "workflows",
                      "generate-tide-current-index.yml")
    with open(wf) as f:
        loop = re.search(r"for datum in ([a-z0-9 ]+); do", f.read()).group(1).split()
    assert sorted(loop) == sorted(ds.SEPARATION_SOURCES)
    assert all(ds.SEPARATION_SOURCES[d]["released_env"] == f"{d.upper()}_SEPARATION_RELEASED" for d in loop)
    assert ds.published("no_such_datum") is False
