# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""NorKyst LAT separation (#54): the Kartverket layer of the MSL-LAT surface,
the pinned model mean, its age limit and the Kartverket gauge reader."""

import hashlib
import json
import os
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest

import datum_separation as ds
import gauge_obs
import generate_datum_separation as gds

HERE = os.path.dirname(os.path.abspath(__file__))
SURFACE = os.path.abspath(os.path.join(HERE, "..", "..", "..", "datums", "msl-lat.gz"))
REGIONS = ("norkyst_south", "norkyst_west", "norkyst_nordland", "norkyst_north")


# --- the norway layer of the surface -----------------------------------------------

@pytest.mark.parametrize("lat,lon,expected", [
    (58.006377, 7.554759, 0.291),   # Tregde: inside DKLAT's area, but Norwegian water
    (59.908559, 10.734510, 0.420),  # Oslo
    (60.398046, 5.320487, 0.955),   # Bergen
    (69.326067, 16.134848, 1.338),  # Andenes
    (70.664750, 23.678690, 1.700),  # Hammerfest
])
def test_norwegian_gauges_take_kartverket_msl_above_lat(lat, lon, expected):
    # expected: MSL above LAT of Kartverket's station sheet (tideapi stationlevels)
    import msl_lat_surface
    _, grids = msl_lat_surface.read(SURFACE)
    assert msl_lat_surface.source_names(grids, [lat], [lon])[0] == "norway"
    got = msl_lat_surface.separation(grids, np.array([lat]), np.array([lon]))[0]
    assert got == pytest.approx(expected, abs=0.02)


def test_norway_comes_before_denmark():
    import msl_lat_surface
    _, grids = msl_lat_surface.read(SURFACE)
    names = [g["name"] for g, _ in grids]
    assert names.index("norway") < names.index("denmark")
    # Skagen stays Danish
    assert msl_lat_surface.source_names(grids, [57.72], [10.59])[0] == "denmark"


# --- the pinned model mean ---------------------------------------------------------

GRID = {"lat0": 60.0, "lon0": 5.0, "inc_lat": 0.01, "inc_lon": 0.02, "ni": 3, "nj": 2}
START, END = "2025-11-01T00:00:00+00:00", "2026-11-01T00:00:00+00:00"


def _mean_file(tmp_path, values_mm, grid=GRID, rid="norkyst_west"):
    path = tmp_path / "mean.npz"
    head = [grid["lat0"], grid["lon0"], grid["inc_lat"], grid["inc_lon"], grid["ni"], grid["nj"]]
    np.savez_compressed(path, **{f"{rid}__mean_mm": np.asarray(values_mm, dtype=np.int16),
                                 f"{rid}__grid": np.array(head, dtype=np.float64),
                                 "start": np.array(START), "end": np.array(END),
                                 "grid_sha256": np.array("ab" * 32), "model_fingerprint": np.array("ef" * 32),
                                 "hours": np.array(8760)})
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    return path, {"file": str(path), "sha256": sha, "start": START, "end": END, "grid_sha256": "ab" * 32,
                  "model_fingerprint": "ef" * 32}


def test_native_mean_at_gives_metres_and_nan_for_no_data(tmp_path):
    path, pin = _mean_file(tmp_path, [[-150, -200, -32768], [0, 12, -32768]])
    pin["file"] = os.path.relpath(path, os.path.join(gds.HERE, "..", ".."))
    data = gds.load_native_mean(pin, str(tmp_path))
    got = gds.native_mean_at(data, "norkyst_west", GRID)
    assert np.allclose(got, [[-0.15, -0.2, np.nan], [0.0, 0.012, np.nan]], equal_nan=True)


@pytest.mark.parametrize("change", [
    {"lat0": 60.001}, {"inc_lon": 0.021}, {"ni": 4},
])
def test_native_mean_at_refuses_another_grid(tmp_path, change):
    _, pin = _mean_file(tmp_path, [[1, 2, 3], [4, 5, 6]])
    with np.load(pin["file"]) as z:
        data = {k: z[k] for k in z.files}
    with pytest.raises(ValueError, match="grid"):
        gds.native_mean_at(data, "norkyst_west", {**GRID, **change})
    with pytest.raises(ValueError, match="not in the model mean"):
        gds.native_mean_at(data, "norkyst_north", GRID)


@pytest.mark.parametrize("key,value", [
    ("sha256", "0" * 64), ("start", "2025-10-01T00:00:00+00:00"), ("end", "2026-10-01T00:00:00+00:00"),
    ("grid_sha256", "cd" * 32),
    ("model_fingerprint", "cd" * 32),
])
def test_load_native_mean_checks_the_pin(tmp_path, key, value):
    path, pin = _mean_file(tmp_path, [[1, 2, 3], [4, 5, 6]])
    pin["file"] = os.path.relpath(path, os.path.join(gds.HERE, "..", ".."))
    with pytest.raises(ValueError, match=key):
        gds.load_native_mean({**pin, key: value}, str(tmp_path))


def test_load_native_mean_downloads_a_url(tmp_path, monkeypatch):
    path, pin = _mean_file(tmp_path, [[1, 2, 3], [4, 5, 6]])
    work = tmp_path / "work"
    work.mkdir()
    got = []

    def fake(url, dest):
        got.append(url)
        with open(dest, "wb") as f:
            f.write(path.read_bytes())
        return dest

    monkeypatch.setattr(gds, "download", fake)
    pin["file"] = "https://example.invalid/releases/download/x/norkyst_mean.npz"
    data = gds.load_native_mean(pin, str(work))
    assert got == [pin["file"]] and int(data["hours"]) == 8760


def test_a_mean_lapses_after_18_months():
    pin = {"end": END}
    end = datetime.fromisoformat(END)
    assert gds.mean_too_old("norkyst", pin, now=end + timedelta(days=548)) is None
    assert "recompute" in gds.mean_too_old("norkyst", pin, now=end + timedelta(days=549))
    ref = gds.mean_pin_ref("norkyst", {**pin, "file": "datums/x/norkyst_mean.npz", "sha256": "1" * 64,
                                       "start": START, "grid_sha256": "ab" * 32}, "norway")
    assert ref["file"] == "norkyst_mean.npz" and ref["max_age_days"] == 548
    assert ref["window_end"] == END and ref["surface_layer"] == "norway"
    assert ref["margin_m"] == gds.NATIVE_MEAN_MARGIN_M["norkyst"] == 0.05
    assert "model_fingerprint" not in ref
    ref = gds.mean_pin_ref("norkyst", {**pin, "file": "x.npz", "sha256": "1" * 64, "start": START,
                                       "grid_sha256": "ab" * 32, "model_fingerprint": "ef" * 32}, "norway")
    assert ref["model_fingerprint"] == "ef" * 32


def _grid(**mean):
    return {"region_id": "norkyst_west", "currents_source_id": "norkyst", "to_datum": "lat",
            "sha256": "5" * 64, "model_mean": {"window_start": START, "window_end": END, **mean}}


def test_validated_status_lapses_with_the_mean():
    end = datetime.fromisoformat(END)
    rep = {"regions": {"norkyst_west": {"verdict": "pass", "sha256": "5" * 64}}}
    g = _grid(max_age_days=548)
    assert ds.is_validated(g, rep, now=end + timedelta(days=548)) is True
    assert ds.is_validated(g, rep, now=end + timedelta(days=549)) is False
    assert ds.is_validated(_grid(max_age_days=548, window_end="2026-11-01"), rep, now=end) is False
    assert ds.is_validated(_grid(max_age_days="x"), rep, now=end) is False
    # a model mean without an age limit (CMEMS MED) does not lapse
    assert ds.is_validated(_grid(), rep, now=end + timedelta(days=5000)) is True


def test_source_describes_the_norkyst_mean():
    g = {**_grid(max_age_days=548, margin_m=0.05), "filename": "norkyst_west_sep_model_native_lat_555555555555.grb2",
         "from_datum": "model_native", "datum_method": "official_grid", "size_bytes": 1,
         "bounds": {"min_lon": 4.0, "min_lat": 58.0, "max_lon": 8.0, "max_lat": 62.0}}
    src = ds.source({"grids": [g], "surface_attribution": "MSL-LAT"}, validation={"regions": {}})
    assert "Nov 2025 to Oct 2026" in src["description"] and "0.05 m towards less water" in src["description"]
    assert "Kartverket" in src["description"] and "CMEMS" not in src["description"]


def test_every_norkyst_region_is_a_known_source():
    assert gds.NATIVE_MEANS["norkyst"][1] == "norway"
    assert "norkyst" in {sid for _, sid, _ in gds.SOURCES}


# --- the Kartverket gauge reader ---------------------------------------------------

KV_XML = b"""<?xml version="1.0" encoding="UTF-8"?>
<tide><locationdata>
<location name="Oslo" code="OSL" latitude="59.908559" longitude="10.734510" obsname="Oslo" obscode="OSL"/>
<reflevelcode>LAT</reflevelcode>
<data type="observation" unit="cm">
<waterlevel value="69.2" time="2026-12-01T00:00:00+00:00" flag="obs"/>
<waterlevel value="66.9" time="2026-12-01T00:10:00+00:00" flag="obs"/>
<waterlevel value="" time="2026-12-01T00:20:00+00:00" flag="obs"/>
<waterlevel value="60.0" time="2026-12-01T00:30:00+00:00" flag="pre"/>
<waterlevel value="64.0" time="2026-12-01T01:00:00+01:00" flag="obs"/>
</data></locationdata></tide>"""


def test_parse_kartverket():
    t, v, code, ref = gauge_obs.parse_kartverket(KV_XML)
    t0 = datetime(2026, 12, 1, tzinfo=timezone.utc).timestamp()
    # the 01:00+01:00 reading is 00:00Z again: kept once
    assert t.tolist() == [t0, t0 + 600] and v.tolist() == pytest.approx([0.692, 0.669])
    assert code == "OSL" and ref == "LAT"


def test_parse_kartverket_raises_on_an_error():
    with pytest.raises(ValueError, match="Kartverket"):
        gauge_obs.parse_kartverket(b"<tide><error>Unknown request</error></tide>")


def test_kartverket_asks_for_lat_and_checks_the_station(monkeypatch):
    urls = []

    def fake(url, cache_dir, name):
        urls.append(url)
        return KV_XML

    monkeypatch.setattr(gauge_obs, "_cached", fake)
    start = datetime(2026, 12, 1, tzinfo=timezone.utc)
    g = {"station": "OSL", "lat": 59.908559, "lon": 10.73451}
    t, v, refs = gauge_obs.kartverket(g, start, start + timedelta(hours=1))
    assert refs == {"LAT"} and len(t) == 2
    assert all("refcode=LAT" in u for u in urls)
    with pytest.raises(ValueError, match="station"):
        gauge_obs.kartverket({**g, "station": "BGO"}, start, start + timedelta(hours=1))


def test_kartverket_gauges_are_on_lat():
    with open(os.path.join(HERE, "..", "gauges.json"), encoding="utf-8") as f:
        regions = json.load(f)["regions"]
    for rid in REGIONS:
        gauges = regions[rid]
        assert gauges, rid
        for g in gauges:
            assert g["source"] == "kartverket" and g["datum"] == "LAT" and g["to_chart_datum_m"] == 0.0
            assert g["station"] == g["id"]


def test_norkyst_south_coverage_floor_is_its_own():
    # the Swedish and Danish Skagerrak coasts are outside Kartverket's grid
    assert gds.MIN_COVERAGE_REGION == {"norkyst_south": 0.70}
    assert gds.MIN_COVERAGE_REGION["norkyst_south"] < gds.MIN_COVERAGE_CLIPPED


def test_window_indices_need_every_hour():
    import norkyst_mean as nm
    t0 = datetime(2025, 11, 1, tzinfo=timezone.utc)
    t = t0.timestamp() + 3600.0 * np.arange(-2, 50)
    idx = nm.window_indices(t, t0, t0 + timedelta(hours=48))
    assert idx.tolist() == list(range(2, 50))
    with pytest.raises(Exception):
        nm.window_indices(np.delete(t, 10), t0, t0 + timedelta(hours=48))


def test_the_pin_names_a_release_asset_of_this_window():
    with open(os.path.join(HERE, "..", "norkyst_mean.json")) as f:
        pin = json.load(f)
    assert pin["file"].startswith("https://github.com/marcelrv/signalk-router-data/releases/download/")
    assert pin["file"].endswith(f"norkyst_mean_{pin['start'][:10].replace('-', '')}_"
                                f"{pin['end'][:10].replace('-', '')}.npz")
    assert pin["hours"] == (datetime.fromisoformat(pin["end"]) - datetime.fromisoformat(pin["start"])).days * 24
    assert gds.mean_too_old("norkyst", pin, now=datetime(2026, 12, 25, tzinfo=timezone.utc)) is None


def test_build_region_clips_to_norway_takes_the_margin_and_refuses_an_old_mean(tmp_path, monkeypatch):
    import norkyst
    path, pin = _mean_file(tmp_path, [[-200, -300, -32768], [-100, -150, -250]])
    layer = "norway"
    monkeypatch.setattr(gds, "native_mean_pin", lambda sid: (layer, "x", pin))
    monkeypatch.setattr(gds, "download", lambda url, p: None)
    lats = np.array([[60.0] * 3, [60.01] * 3])
    lons = np.array([[5.0, 5.02, 5.04]] * 2)
    monkeypatch.setattr(gds, "read_grid", lambda p: (GRID, lats, lons, np.ones((2, 3), bool)))
    monkeypatch.setattr(gds, "separation_grid", lambda la, lo, surface, mdt=None: 1.0 - mdt)
    names = np.array(["norway", "norway", "norway", "norway", "denmark", "norway"], dtype=object)
    monkeypatch.setattr(gds.msl_lat_surface, "source_names", lambda surface, la, lo: names)
    monkeypatch.setattr(gds, "mean_too_old", lambda sid, p: None)
    monkeypatch.setitem(gds.NATIVE_MEAN_LIVE_GRID, "norkyst", lambda: pin["model_fingerprint"])
    out, work = tmp_path / "out0", tmp_path / "work0"
    out.mkdir()
    work.mkdir()
    with pytest.raises(ValueError, match="needs 85%"):  # 4 of 6 cells, below the clipped floor
        gds.build_region(norkyst, "norkyst", None, "norkyst_west", {"vertical_datum": "model_native"},
                         None, str(out), str(work), {})
    monkeypatch.setitem(gds.MIN_COVERAGE_REGION, "norkyst_west", 0.6)
    out, work = tmp_path / "out", tmp_path / "work"
    out.mkdir()
    work.mkdir()
    entry = gds.build_region(norkyst, "norkyst", None, "norkyst_west", {"vertical_datum": "model_native"},
                             None, str(out), str(work), {})
    assert entry["datum_method"] == "official_grid" and entry["model_mean"]["margin_m"] == 0.05
    _, _, values = __import__("validate_datum").read_separation(str(out / entry["filename"]))
    # 1 - mean - 0.05; no value outside norway or without a mean
    assert np.allclose(values, [[1.15, 1.25, np.nan], [1.05, np.nan, 1.20]], atol=0.01, equal_nan=True)
    monkeypatch.setattr(gds, "mean_too_old", lambda sid, p: "too old")
    with pytest.raises(ValueError, match="too old"):
        gds.build_region(norkyst, "norkyst", None, "norkyst_west", {"vertical_datum": "model_native"},
                         None, str(out), str(work), {})


def test_build_region_refuses_a_mean_of_another_live_grid(tmp_path, monkeypatch):
    import norkyst
    _, pin = _mean_file(tmp_path, [[-200, -300, -32768], [-100, -150, -250]])
    monkeypatch.setattr(gds, "native_mean_pin", lambda sid: ("norway", "x", pin))
    monkeypatch.setattr(gds, "mean_too_old", lambda sid, p: None)
    monkeypatch.setattr(gds, "download", lambda url, p: None)
    lats = np.array([[60.0] * 3, [60.01] * 3])
    lons = np.array([[5.0, 5.02, 5.04]] * 2)
    monkeypatch.setattr(gds, "read_grid", lambda p: (GRID, lats, lons, np.ones((2, 3), bool)))
    calls = []
    monkeypatch.setitem(gds.NATIVE_MEAN_LIVE_GRID, "norkyst", lambda: calls.append(1) or "cd" * 32)
    cache = {}
    for rid in ("norkyst_west", "norkyst_north"):
        with pytest.raises(ValueError, match="recompute the mean"):
            gds.build_region(norkyst, "norkyst", None, rid, {"vertical_datum": "model_native"},
                             None, str(tmp_path), str(tmp_path), cache)
    assert len(calls) == 1  # read once per source


def test_region_means_is_the_mean_of_the_regridded_levels():
    import norkyst_mean as nm
    from generate_dcsm_gribs import build_regridder, target_axes
    from waterlevel import regrid_wet
    # a 6 x 6 native grid, all sea, one cell stuck (no mean, and left out of the
    # water level as generate_norkyst_gribs leaves out stuck cells)
    lat, lon = np.meshgrid(np.linspace(60, 60.05, 6), np.linspace(5, 5.1, 6), indexing="ij")
    rng = np.random.default_rng(1)
    levels = rng.normal(0, 0.3, (5, 6, 6)) + (lat - 60) * 10  # metres, 5 hours
    stuck = np.zeros(lat.shape, bool)
    stuck[2, 3] = True
    sea = np.ones(lat.shape, bool)
    mean_mm = np.round(levels.mean(axis=0) * 1000).astype(np.int16)
    mean_mm[stuck] = nm.NODATA_MM
    bounds = {"min_lon": 5.0, "min_lat": 60.0, "max_lon": 5.1, "max_lat": 60.05}
    region = {"r": {"bounds": bounds, "target_res_lat_deg": 0.005, "target_res_lon_deg": 0.01}}
    got = nm.region_means(mean_mm, lat, lon, sea, stuck, regions=region)["r__mean_mm"]
    # the generator: regridder on the sea cells, stuck cells left out per hour
    lats, lons = target_axes(bounds, 0.005, 0.01)
    mat, valid, _ = build_regridder(lat, lon, sea, lats, lons)
    hourly = [regrid_wet(mat, valid.ravel(), z[sea], (sea & ~stuck)[sea])[0] for z in levels]
    want = np.mean(hourly, axis=0).reshape(got.shape)
    ok = got != nm.NODATA_MM
    assert ok.mean() > 0.9
    assert np.allclose(got[ok] / 1000, want[ok], atol=0.0015)
    with pytest.raises(ValueError, match="land"):
        nm.region_means(mean_mm, lat, lon, np.zeros(lat.shape, bool), stuck, regions=region)
    with pytest.raises(ValueError, match="not stuck"):  # a cell that missed hours
        nm.region_means(mean_mm, lat, lon, sea, np.zeros(lat.shape, bool), regions=region)


def test_kartverket_skips_nodata_and_refuses_another_datum(monkeypatch):
    start = datetime(2026, 12, 1, tzinfo=timezone.utc)
    g = {"station": "OSL", "lat": 59.908559, "lon": 10.73451}
    answers = {"nodata": b"<tide><locationdata><nodata/></locationdata></tide>",
               "cd": KV_XML.replace(b"<reflevelcode>LAT", b"<reflevelcode>CD"),
               "empty": KV_XML.split(b"<data")[0] + b"</locationdata></tide>"}
    for kind, raw in answers.items():
        monkeypatch.setattr(gauge_obs, "_cached", lambda url, c, n, raw=raw: raw)
        if kind == "cd":
            with pytest.raises(ValueError, match="not LAT"):
                gauge_obs.kartverket(g, start, start + timedelta(hours=1))
        else:
            t, v, _ = gauge_obs.kartverket(g, start, start + timedelta(hours=1))
            assert len(t) == 0


def test_validator_refuses_another_norkyst_grid(monkeypatch):
    import types

    import netCDF4

    import norkyst
    import validate_datum
    closed = []
    class Fake(dict):
        def set_auto_mask(self, on):
            pass

        def close(self):
            closed.append(1)

    fake = Fake(time=types.SimpleNamespace(shape=(100,)))
    seen = []
    monkeypatch.setattr(netCDF4, "Dataset", lambda url: fake)
    monkeypatch.setattr(norkyst, "model_fingerprint", lambda ds, k: seen.append(k) or "cd" * 32)
    with pytest.raises(ValueError, match="pinned mean"):
        validate_datum.Norkyst("norkyst_west", "ab" * 32)
    assert closed and seen == [70]  # the hour the regridder's land mask is read from


def test_validator_leaves_out_stuck_cells_as_the_generator_does():
    import scipy.sparse as sp

    import generate_norkyst_gribs as gen
    import validate_datum
    assert (validate_datum.STUCK_RANGE_M, validate_datum.STUCK_MIN_STEPS) == \
        (gen.STUCK_RANGE_M, gen.MIN_STEPS_FOR_STUCK_CHECK)
    n = 48
    varying = 0.5 * np.sin(np.arange(n) / 4.0)

    class Var:
        def __getitem__(self, key):
            k, j, i = key
            cell = varying if i == 0 else np.full(n, 1.0)  # cell 1 is stuck at 1 m
            return np.ma.masked_invalid(cell[k])

    m = object.__new__(validate_datum.Norkyst)
    m.ds = {"zeta": Var()}
    m.lats, m.lons = np.array([60.0, 60.01]), np.array([5.0, 5.02])
    m.valid = np.ones((2, 2), bool)
    m.mat = sp.csr_matrix(np.array([[0.6, 0.4]] + [[0.0, 0.0]] * 3))
    m.wet_rc = (np.array([0, 0]), np.array([0, 1]))
    t0 = datetime(2026, 12, 1, tzinfo=timezone.utc)
    m.t = t0.timestamp() + 3600.0 * np.arange(n)
    sep = (m.lats, m.lons, np.array([[1.0, np.nan], [np.nan, np.nan]]))
    got = m.series({"lat": 60.0, "lon": 5.0}, sep, t0, t0 + timedelta(hours=n))
    assert np.allclose(got["v"], varying)  # renormalised over the varying cell, as regrid_wet does


def test_stuck_hours_are_judged_per_run_sized_block():
    import validate_datum as vd
    n = 3 * vd.STUCK_BLOCK_H
    z = np.concatenate([np.full(vd.STUCK_BLOCK_H, -1.0), np.full(vd.STUCK_BLOCK_H, -0.98),
                        -0.98 + 0.1 * np.sin(np.arange(vd.STUCK_BLOCK_H))])
    got = vd.stuck_hours(z)
    # flat within each of the first two blocks, though it moves 0.02 m between them
    assert got[:2 * vd.STUCK_BLOCK_H].all() and not got[2 * vd.STUCK_BLOCK_H:].any()
    z[5] = np.nan  # a gap: that block is not judged stuck
    assert not vd.stuck_hours(z)[:vd.STUCK_BLOCK_H].any() and got.size == n


def test_kartverket_does_not_keep_a_rejected_answer(tmp_path, monkeypatch):
    monkeypatch.setattr(gauge_obs, "_get", lambda url: KV_XML.replace(b"<reflevelcode>LAT", b"<reflevelcode>CD"))
    start = datetime(2025, 12, 1, tzinfo=timezone.utc)  # old enough to be cached
    g = {"station": "OSL", "lat": 59.908559, "lon": 10.73451}
    with pytest.raises(ValueError, match="not LAT"):
        gauge_obs.kartverket(g, start, start + timedelta(hours=1), cache_dir=str(tmp_path))
    assert not list(tmp_path.rglob("*.xml"))
    monkeypatch.setattr(gauge_obs, "_get", lambda url: KV_XML)
    gauge_obs.kartverket(g, start, start + timedelta(hours=1), cache_dir=str(tmp_path))
    assert len(list(tmp_path.rglob("*.xml"))) == 1


def test_model_fingerprint_leaves_out_h_but_not_the_sea_mask():
    import norkyst

    class Var:
        def __init__(self, a):
            self.a, self.shape = a, a.shape

        def __getitem__(self, k):
            return self.a[k]

    lon, lat = np.meshgrid(np.arange(4.0), np.arange(3.0))
    zeta = np.ma.masked_array(np.zeros((240, 3, 4)), mask=np.zeros((240, 3, 4), bool))
    zeta.mask[:, 0, 0] = True

    def ds(h, z):
        return {"lon": Var(lon), "lat": Var(lat), "h": Var(h), "zeta": Var(z), "time": Var(np.arange(240.0))}

    a = norkyst.model_fingerprint(ds(np.full((3, 4), 100.0), zeta))
    # h re-packed to five significant digits: same model
    assert norkyst.model_fingerprint(ds(np.full((3, 4), 100.0078), zeta)) == a
    assert norkyst.model_fingerprint({**ds(np.full((3, 4), 100.0), zeta), "lon": Var(lon + 1e-9)}) != a
    z2 = zeta.copy()
    z2.mask = zeta.mask.copy()
    z2.mask[:, 1, 1] = True  # a sea cell became land
    assert norkyst.model_fingerprint(ds(np.full((3, 4), 100.0), z2)) != a


def test_the_committed_norkyst_entries_match_the_pin():
    with open(os.path.join(HERE, "..", "norkyst_mean.json")) as f:
        pin = json.load(f)
    assert len(pin["model_fingerprint"]) == 64 and len(pin["grid_sha256"]) == 64
    want = gds.mean_pin_ref("norkyst", pin, "norway")
    grids = [g for g in ds.load()["grids"] if g["currents_source_id"] == "norkyst"]
    assert len(grids) == 4 and all(g["model_mean"] == want for g in grids)
