# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""Interpolation of FES2014 constants and the --refresh mode of fes_to_utcef.py."""
import json
import math
import os
import sys
import zipfile
from datetime import datetime, timezone

import pytest

np = pytest.importorskip("numpy")
netCDF4 = pytest.importorskip("netCDF4")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "FES2014"))
import fes_to_utcef as ftu  # noqa: E402

LON = np.array([0.0, 1.0, 2.0])
LAT = np.array([50.0, 51.0, 52.0])


def grid(amp, phase, land=()):
    amp = np.ma.array(np.broadcast_to(np.asarray(amp, float), (3, 3)).copy(), mask=np.zeros((3, 3), bool))
    for j, i in land:
        amp[j, i] = np.ma.masked
    return ftu.to_complex(amp, np.broadcast_to(np.asarray(phase, float), (3, 3)))


def at(lon, lat, z):
    amp, phase = ftu.to_amp_phase(ftu.bilinear_interpolate(lon, lat, LON, LAT, z))
    return float(amp[0]), float(phase[0])


def phase_diff(a, b):
    return abs((a - b + 180) % 360 - 180)


@pytest.mark.parametrize("left,right,expected", [
    (359.0, 1.0, 0.0),      # 0..360 convention
    (179.0, -179.0, 180.0),  # -180..180 convention, as in the FES2014 files
    (10.0, 20.0, 15.0),
])
def test_phase_is_not_averaged_across_the_wrap(left, right, expected):
    amp, phase = at(0.5, 50.5, grid(2.0, [left, right, right]))
    assert phase_diff(phase, expected) < 1e-6
    assert amp == pytest.approx(2.0, rel=0.01)


def test_opposite_phases_cancel():
    amp, _ = at(0.5, 50.0, grid(2.0, [0.0, 180.0, 180.0]))
    assert amp == pytest.approx(0.0, abs=1e-12)


def test_water_node_next_to_land_keeps_its_own_value():
    z = grid([[1, 2, 3], [4, 5, 6], [7, 8, 9]], [[0, 10, 20], [30, 40, 50], [60, 70, 80]], land=[(0, 0), (1, 0)])
    assert at(1.0, 51.0, z) == pytest.approx((5.0, 40.0))
    assert at(2.0, 52.0, z) == pytest.approx((9.0, 80.0))  # last row and column


def test_coastal_weights_follow_the_distance():
    # Corners (0,0) is land. Close to node (0,1) its value dominates; the old
    # plain mean of the three water corners gave 4.0 everywhere in the cell.
    z = grid([[9, 1, 1], [1, 10, 1], [1, 1, 1]], 0.0, land=[(0, 0)])
    w01, w10, w11 = 0.9 * 0.9, 0.1 * 0.1, 0.9 * 0.1
    expected = (w01 * 1 + w10 * 1 + w11 * 10) / (w01 + w10 + w11)
    assert at(0.9, 50.1, z)[0] == pytest.approx(expected)


def test_no_water_corner_gives_nan_and_outside_raises():
    z = grid(1.0, 0.0, land=[(0, 0), (0, 1), (1, 0), (1, 1)])
    assert np.isnan(ftu.bilinear_interpolate(0.5, 50.5, LON, LAT, z)[0])
    with pytest.raises(ValueError, match="outside"):
        ftu.bilinear_interpolate(2.5, 50.5, LON, LAT, z)
    with pytest.raises(ValueError, match="outside"):
        ftu.bilinear_interpolate(0.5, 49.0, LON, LAT, z)


def test_rounded_phase_is_never_360():
    assert ftu.rounded_phase(359.996) == 0.0
    assert ftu.rounded_phase(359.99) == 359.99


# --- a small global FES tree: 10° grid, land at (lat 50, lon 0) and (50, 180)

STEP = 10.0


OFFSET = {"amplitude": 0.0, "Ua": 20.0, "Va": 50.0}


def field(con, lon, lat, var="amplitude"):
    """A smooth complex field (cm, cm/s), different per constituent and variable,
    whose phase crosses 0/360 and +-180."""
    k = 1 + ftu.CONSTITUENTS.index(con)
    off = OFFSET[var]
    return (10.0 + off + k + 0.05 * lat) * np.exp(-1j * np.radians(3.0 * lon + 2.0 * lat + 40.0 * k + off))


@pytest.fixture
def fes(tmp_path):
    lon = np.arange(0.0, 360.0, STEP)
    lat = np.arange(-90.0, 90.1, STEP)
    lo, la = np.meshgrid(lon, lat)
    land = (la == 50.0) & ((lo == 0.0) | (lo == 180.0))
    for sub, amp_var, phase_var in (("ocean_tide_extrapolated", "amplitude", "phase"),
                                    ("eastward_velocity", "Ua", "Ug"), ("northward_velocity", "Va", "Vg")):
        (tmp_path / "fes" / sub).mkdir(parents=True)
        for con in ftu.CONSTITUENTS:
            z = field(con, lo, la, amp_var)
            with netCDF4.Dataset(str(tmp_path / "fes" / sub / f"{con}.nc"), "w") as nc:
                nc.createDimension("lat", len(lat))
                nc.createDimension("lon", len(lon))
                nc.createVariable("lat", "f8", ("lat",))[:] = lat
                nc.createVariable("lon", "f8", ("lon",))[:] = lon
                for name, v in ((amp_var, np.abs(z)), (phase_var, np.degrees(-np.angle(z)))):
                    nc.createVariable(name, "f8", ("lat", "lon"), fill_value=1e20)[:] = np.ma.array(v, mask=land)
    return str(tmp_path / "fes")


@pytest.mark.parametrize("lon", [-180.0, 180.0, 170.0, -170.0, 0.0, -10.0, 350.0])
def test_nodes_at_the_seams_are_exact(fes, lon):
    sampler = ftu.RegionCurrentSampler(fes, [lon, 30.0, lon, 40.0], ftu.CONSTITUENTS)
    got = sampler.sample(40.0, lon)
    assert list(got) == [c.upper() for c in ftu.CONSTITUENTS]
    for con in ftu.CONSTITUENTS:
        for c, var in (("u", "Ua"), ("v", "Va")):
            z = field(con, lon % 360.0, 40.0, var)
            assert got[con.upper()][f"{c}_amplitude"] == pytest.approx(abs(z) / 100, abs=1e-5)
            assert phase_diff(got[con.upper()][f"{c}_phase_g"], np.degrees(-np.angle(z))) < 0.006
    z = field("m2", lon % 360.0, 40.0)
    amp, phase = ftu.extract_from_netcdf(os.path.join(fes, "ocean_tide_extrapolated", "m2.nc"), 40.0, lon)
    assert amp == pytest.approx(abs(z)) and phase_diff(phase, np.degrees(-np.angle(z))) < 1e-6


def test_sampler_window_does_not_change_the_result(fes):
    small = ftu.RegionCurrentSampler(fes, [-5.0, 31.0, 5.0, 39.0], ftu.CONSTITUENTS)
    large = ftu.RegionCurrentSampler(fes, [-180.0, -60.0, 180.0, 60.0], ftu.CONSTITUENTS)
    assert small.sample(33.0, -4.0) == large.sample(33.0, -4.0)
    for lon in (165.0, 175.1, 179.9, -179.9):  # the whole-globe window has no gap
        near = ftu.RegionCurrentSampler(fes, [lon, 33.0, lon, 33.0], ftu.CONSTITUENTS)
        assert near.sample(33.0, lon) == large.sample(33.0, lon)


def test_height_constituents_are_in_metres(fes):
    got = ftu.height_constituents(fes, 40.0, -10.0)
    for con in ftu.CONSTITUENTS:
        z = field(con, 350.0, 40.0)
        assert got[con.upper()]["amplitude"] == pytest.approx(abs(z) / 100, abs=1e-5)
        assert phase_diff(got[con.upper()]["phase_g"], np.degrees(-np.angle(z))) < 0.006


@pytest.mark.parametrize("delta", [1e-12, 1e-9, 5e-7, 2e-6])
def test_position_just_below_a_node(fes, delta):
    path = os.path.join(fes, "ocean_tide_extrapolated", "m2.nc")
    assert ftu.extract_from_netcdf(path, 40.0 - delta, 10.0 - delta)[0] == pytest.approx(
        abs(field("m2", 10.0, 40.0)), abs=1e-3)


def test_is_water_and_sampling_on_land(fes):
    sampler = ftu.RegionCurrentSampler(fes, [-20.0, 30.0, 20.0, 60.0], ftu.CONSTITUENTS)
    assert not sampler.is_water(51.0, 1.0)
    assert sampler.is_water(51.0, 9.0)
    dateline = ftu.RegionCurrentSampler(fes, [170.0, 30.0, 190.0, 60.0], ftu.CONSTITUENTS)
    assert not dateline.is_water(50.0, -179.0)
    assert not dateline.is_water(50.0, 179.0)
    assert dateline.is_water(50.0, -170.0)
    with pytest.raises(ValueError, match="no FES2014 current"):
        sampler.sample(50.0, 0.0)


def region_config():
    return {
        "title": "Test", "bbox": [-20.0, 30.0, 20.0, 60.0],
        "stations": [
            {"id": "PORT", "name": "Port", "lat": 42.0, "lon": 3.0, "chart_datum": "LAT",
             "mean_sea_level": 1.5, "prediction_method": "harmonic_constituents_heights"},
            {"id": "REL", "name": "Rel", "lat": 43.0, "lon": 4.0, "reference_port": "PORT",
             "prediction_method": "relative_time_offset"},
            {"id": "CUR", "name": "Cur", "lat": 44.0, "lon": -4.0,
             "prediction_method": "harmonic_constituents_currents"}],
        "current_grids": [{"id_prefix": "G", "step": 5.0, "lat_min": 35.0, "lat_max": 55.0,
                           "lon_min": -10.0, "lon_max": 10.0}],
    }


def load(path):
    with zipfile.ZipFile(path) as z:
        return z.read(z.namelist()[0]).decode("utf-8"), z.namelist()


def test_refresh_restores_a_fresh_build_and_keeps_everything_else(fes, tmp_path):
    ftu.build_region("r", region_config(), fes, str(tmp_path))
    path = str(tmp_path / "r.utcef")
    good = json.loads(load(path)[0])
    assert len(good["dataset"]["features"]) > 10

    # A culled, wrongly interpolated file with another member and 1-space indent.
    old = json.loads(json.dumps(good))
    dropped = old["dataset"]["features"].pop()["id"]
    for f in old["dataset"]["features"]:
        for c in f["properties"].get("harmonic_constituents", {}).values():
            for k in c:
                c[k] = 1.0
    old["metadata"].update(license="old", citation_required="old")
    old["metadata"]["culling"] = {"near_source": "noaa", "removed_features": 1}
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("r.json", json.dumps(old, indent=1, ensure_ascii=False))
        z.writestr("other.json", b"{}")

    now = datetime(2027, 1, 2, 3, 4, 5, tzinfo=timezone.utc)
    assert ftu.refresh_file(path, fes, now) == len(old["dataset"]["features"])
    text, names = load(path)
    new = json.loads(text)
    assert names == ["r.json", "other.json"]
    assert text == json.dumps(new, indent=1, ensure_ascii=False)
    assert dropped not in [f["id"] for f in new["dataset"]["features"]]
    assert new["dataset"]["features"] == good["dataset"]["features"][:-1]
    assert new["metadata"] == {**old["metadata"], **ftu.LICENSE_METADATA, "dataset_version": "2027.01.02",
                               "last_updated": "2027-01-02T03:04:05Z"}


def test_grid_outside_the_region_box_is_sampled(fes, tmp_path):
    config = region_config()
    config["bbox"] = [-1.0, 41.0, 1.0, 42.0]
    ftu.build_region("small", config, fes, str(tmp_path))
    ftu.build_region("full", region_config(), fes, str(tmp_path))
    small, full = (json.loads(load(str(tmp_path / f"{n}.utcef"))[0]) for n in ("small", "full"))
    assert small["dataset"] == full["dataset"]


def test_grid_across_180_is_built(fes, tmp_path):
    """A box with west > east runs east across 180°: points on both sides, in -180..180."""
    config = {"title": "Dateline", "bbox": [160.0, 30.0, -160.0, 60.0], "stations": [],
              "current_grids": [{"id_prefix": "D", "step": 5.0, "lat_min": 30.0, "lat_max": 40.0,
                                 "lon_min": 160.0, "lon_max": -160.0}]}
    ftu.build_region("d", config, fes, str(tmp_path))
    payload = json.loads(load(str(tmp_path / "d.utcef"))[0])
    assert "grid" not in payload["metadata"]
    features = payload["dataset"]["features"]
    lons = [160.0, 165.0, 170.0, 175.0, 180.0, -175.0, -170.0, -165.0, -160.0]
    assert [f["geometry"]["coordinates"] for f in features] == [[lon, lat] for lat in (30.0, 35.0, 40.0)
                                                                 for lon in lons]
    assert len({f["id"] for f in features}) == len(features)
    for f in features:
        lon, lat = f["geometry"]["coordinates"]
        # Bilinear on the 10° grid, in 0..360, without land.
        west, south = math.floor(lon % 360.0 / STEP) * STEP, math.floor(lat / STEP) * STEP
        wx, wy = (lon % 360.0 - west) / STEP, (lat - south) / STEP
        for con in ftu.CONSTITUENTS:
            got = f["properties"]["harmonic_constituents"][con.upper()]
            for c, var in (("u", "Ua"), ("v", "Va")):
                z = sum(w * field(con, west + dx, south + dy, var) for dx, dy, w in (
                    (0, 0, (1 - wx) * (1 - wy)), (STEP, 0, wx * (1 - wy)),
                    (0, STEP, (1 - wx) * wy), (STEP, STEP, wx * wy)))
                assert got[f"{c}_amplitude"] == pytest.approx(abs(z) / 100, abs=1e-5)
                assert phase_diff(got[f"{c}_phase_g"], np.degrees(-np.angle(z))) < 0.006


@pytest.mark.parametrize("bbox, extra", [
    ([150.0, 30.0, 175.0, 40.0], None),  # the grid crosses 180°, the box does not
    ([160.0, 30.0, -160.0, 40.0], (-20.0, 20.0)),  # and a second grid across 0°
])
def test_sampler_window_covers_every_grid(fes, tmp_path, bbox, extra):
    grid = {"id_prefix": "D", "step": 5.0, "lat_min": 30.0, "lat_max": 40.0, "lon_min": 160.0, "lon_max": -160.0}
    config = {"title": "T", "bbox": bbox, "stations": [], "current_grids": [grid]}
    if extra:
        config["current_grids"].append({**grid, "id_prefix": "Z", "lon_min": extra[0], "lon_max": extra[1]})
    ftu.build_region("t", config, fes, str(tmp_path))
    lons = {f["geometry"]["coordinates"][0] for f in json.loads(load(str(tmp_path / "t.utcef"))[0])["dataset"]["features"]}
    want = {160.0, 165.0, 170.0, 175.0, 180.0, -175.0, -170.0, -165.0, -160.0}
    if extra:
        want |= {-20.0, -15.0, -10.0, -5.0, 0.0, 5.0, 10.0, 15.0, 20.0}
    assert lons == want


@pytest.mark.parametrize("sub", ["ocean_tide_extrapolated", "eastward_velocity", "northward_velocity"])
def test_missing_file_stops_the_build(fes, tmp_path, sub):
    os.remove(os.path.join(fes, sub, "k1.nc"))
    with pytest.raises(FileNotFoundError, match="k1.nc"):
        ftu.build_region("r", region_config(), fes, str(tmp_path))
    assert not os.path.exists(str(tmp_path / "r.utcef"))


@pytest.mark.parametrize("method", ["harmonic_constituents_heights", "harmonic_constituents_currents"])
def test_station_without_water_stops_the_build(fes, tmp_path, method):
    config = region_config()
    config["stations"] = [{"id": "LAND", "name": "Land", "lat": 50.0, "lon": 0.0, "chart_datum": "LAT",
                           "prediction_method": method}]
    with pytest.raises(ValueError, match="no FES2014"):
        ftu.build_region("r", config, fes, str(tmp_path))


@pytest.mark.parametrize("change,message", [
    ({"lat": 50.0, "lon": 0.0}, "no FES2014"), ({"reference_port": "NOPE"}, "unknown reference_port")])
def test_bad_relative_station_stops_the_build(fes, tmp_path, change, message):
    config = region_config()
    config["stations"][1].update(change)
    with pytest.raises(ValueError, match=message):
        ftu.build_region("r", config, fes, str(tmp_path))


def test_spring_and_neap_rates(monkeypatch):
    amps = {"m2.nc": 100.0, "s2.nc": 40.0}  # cm/s, all phases equal
    monkeypatch.setattr(ftu, "fes_subdir", lambda root, kind: root)
    monkeypatch.setattr(ftu, "extract_from_netcdf",
                        lambda path, *a, **k: (amps[os.path.basename(path)], 30.0))
    peak = ftu.simulate_relative_table(0, 0, 0, 0, "x")[6]
    knots = 0.0194384 * 2 ** 0.5  # u and v are equal
    assert peak["hour"] == 0 and peak["direction"] == 45
    assert peak["spring_rate"] == round(140 * knots, 1)  # M2 + S2
    assert peak["neap_rate"] == round(60 * knots, 1)  # M2 - S2


def test_refresh_failure_leaves_the_file_alone(fes, tmp_path, monkeypatch):
    ftu.build_region("r", region_config(), fes, str(tmp_path))
    path = str(tmp_path / "r.utcef")
    before = open(path, "rb").read()

    def fail(*_):
        raise OSError("disk full")
    monkeypatch.setattr(ftu.os, "replace", fail)
    with pytest.raises(OSError, match="disk full"):
        ftu.refresh_file(path, fes)
    assert open(path, "rb").read() == before
    assert not os.path.exists(path + ".tmp")
    monkeypatch.undo()

    doc = json.loads(load(path)[0])
    doc["dataset"]["features"].append(doc["dataset"]["features"][-1])
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("r.json", json.dumps(doc))
    with pytest.raises(ValueError, match="duplicate feature ids"):
        ftu.refresh_file(path, fes)


def test_refresh_refuses_other_sources_and_skips_empty_files(fes, tmp_path):
    ftu.build_region("r", region_config(), fes, str(tmp_path))
    path = str(tmp_path / "r.utcef")
    payload = json.loads(load(path)[0])
    for change, result in (({"catalog": {"source": "noaa"}}, None), ({}, 0)):
        doc = {"metadata": {**payload["metadata"], **change}, "dataset": {"features": []}}
        with zipfile.ZipFile(path, "w") as z:
            z.writestr("r.json", json.dumps(doc))
        before = open(path, "rb").read()
        if result is None:
            with pytest.raises(ValueError, match="not a FES2014 file"):
                ftu.refresh_file(path, fes)
        else:
            assert ftu.refresh_file(path, fes) == result
        assert open(path, "rb").read() == before
