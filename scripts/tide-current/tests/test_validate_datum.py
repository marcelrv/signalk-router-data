# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""Gauge check of the LAT separation grids (#56): scoring and gate, the gauge
readers, the ARCO chunk reader and the committed gauge list. Offline."""

import json
import math
import os
import re

import numpy as np
import pytest

import datum_separation
import gauge_obs
import msl_lat_surface
import validate_datum as vd

import cmems_bal  # sources/, on the path through validate_datum (generate_datum_separation)

HERE = os.path.dirname(os.path.abspath(__file__))
SURFACE = os.path.abspath(os.path.join(HERE, "..", "..", "..", "datums", "msl-lat.gz"))
GAUGES = os.path.join(HERE, "..", "gauges.json")

HOUR = 3600.0
M2 = 12.4206 * HOUR


def tide(t, amp=2.0, msl=3.0, phase_s=0.0):
    return msl + amp * np.cos(2 * np.pi * (t - phase_s) / M2)


def hours(days=30):
    return np.arange(0, days * 24) * HOUR


# ---------------------------------------------------------------------------
# match / lag / storms / bounds
# ---------------------------------------------------------------------------

def test_match_interpolates_and_drops_gaps_and_outside():
    to = np.array([0, 600, 1200, 9000, 9600]) * 1.0
    vo = np.array([0, 1, 2, 3, 4]) * 1.0
    tm = np.array([-600, 300, 1200, 5000, 9300, 20000]) * 1.0
    vm = np.array([9, 9, 9, 9, 9, np.nan])
    t, m, o = vd.match(tm, vm, to, vo, max_gap_s=7200)
    # -600 and 20000 are outside, 5000 falls in a 7800 s gap.
    assert list(t) == [300, 1200, 9300]
    assert np.allclose(o, [0.5, 2.0, 3.5])


def test_best_lag_finds_a_shift():
    t = hours(3)
    to = np.arange(0, 3 * 86400, 600.0)
    obs = tide(to)
    model = tide(t, phase_s=-30 * 60)  # model 30 min early
    assert vd.best_lag(t, model, to, obs) == 30
    assert vd.best_lag(t, tide(t), to, obs) == 0


def test_storm_days_ignore_a_constant_offset_and_catch_a_surge_day():
    t = hours(10)
    r = np.full(t.size, -0.4)
    assert vd.storm_days(t, r) == set()
    r[24 * 3:24 * 4] += 0.5
    assert vd.storm_days(t, r) == {3}


def test_storm_days_are_capped():
    t = hours(10)
    r = np.zeros(t.size)
    r[:24 * 5] = 1.0  # half the days off by 1 m: at most 20 % are dropped
    assert len(vd.storm_days(t, r)) == 2


def test_lower_bound_official_and_margined():
    assert vd.lower_bound("france", 3.0) == pytest.approx(-0.35)
    assert vd.lower_bound("ram", 1.0) == pytest.approx(-0.35)
    assert vd.lower_bound("eot20", 3.0) == pytest.approx(-1.25)
    assert vd.lower_bound("eot20", 1.5) == pytest.approx(-0.75)


# ---------------------------------------------------------------------------
# score / region verdict
# ---------------------------------------------------------------------------

def _score(offset, surface="france", sep=3.0, noise=0.0, days=30, drop=0.0):
    t = hours(days)
    rng = np.random.default_rng(1)
    obs = tide(t)
    model = obs + offset + noise * rng.standard_normal(t.size)
    keep = rng.random(t.size) >= drop
    return vd.score(t, model, t[keep], obs[keep], days * 24, surface, sep)


def test_score_pass_on_a_small_offset():
    s = _score(-0.05, noise=0.03)
    assert s["verdict"] == "pass", s
    assert s["bias_m"] == pytest.approx(-0.05, abs=0.01)
    assert s["lag_min"] == 0
    assert s["amp_ratio"] == pytest.approx(1.0, abs=0.02)


def test_score_fails_too_much_water():
    s = _score(+0.15)
    assert s["verdict"] == "fail"
    assert any("too much water" in r for r in s["reasons"])


def test_score_warns_on_p95_but_passes_with_a_small_bias():
    s = _score(0.0, noise=0.15)
    assert s["verdict"] == "pass"
    assert any(w.startswith("p95") for w in s["warnings"])


def test_score_lower_bound_depends_on_the_surface():
    assert _score(-0.30, surface="france")["verdict"] == "pass"
    assert _score(-0.40, surface="france")["verdict"] == "fail"
    assert _score(-0.30, surface="eot20", sep=3.0)["verdict"] == "pass"
    assert _score(-0.70, surface="eot20", sep=1.5)["verdict"] == "pass"
    assert _score(-0.80, surface="eot20", sep=1.5)["verdict"] == "fail"
    # A wrong sign or a large offset still fails on a margined surface.
    assert _score(-2.0, surface="eot20", sep=3.0)["verdict"] == "fail"


def test_accept_low_passes_only_a_below_floor_bias_with_a_reason():
    low = _score(-0.40, surface="france")
    assert low["verdict"] == "fail" and low["below_floor"]
    ok = vd.accept_low(low, "chart datum below LAT, source X")
    assert ok["verdict"] == "pass" and ok["reasons"] == []
    assert ok["accepted_low"] == "chart datum below LAT, source X"
    assert any(w.startswith("safe side, bias -0.40") for w in ok["warnings"])
    assert vd.accept_low(low, None)["verdict"] == "fail"
    assert vd.accept_low(low, "")["verdict"] == "fail"
    # Too much water is never accepted.
    high = _score(+0.15)
    assert vd.accept_low(high, "reason")["verdict"] == "fail"
    assert vd.accept_low(_score(-0.05), "reason") == _score(-0.05)
    # Only down to ACCEPT_LOW_MAX_M below the floor (-0.35 on france).
    assert vd.accept_low(_score(-0.80), "reason")["verdict"] == "pass"
    far = vd.accept_low(_score(-0.90), "reason")
    assert far["verdict"] == "fail" and "does not cover" in far["reasons"][-1]
    row = {"verdict": "fail", "below_floor": True, "reasons": ["bias"], "warnings": [], "min_bias_m": -0.283}
    assert vd.accept_low({**row, "bias_m": -0.783}, "reason")["verdict"] == "pass"  # exactly 0.5 m
    assert vd.accept_low({**row, "bias_m": -0.784}, "reason")["verdict"] == "fail"


def test_accept_low_per_gauge_cap():
    row = {"verdict": "fail", "below_floor": True, "reasons": ["bias"], "warnings": [], "min_bias_m": -0.35}
    assert vd.accept_low({**row, "bias_m": -0.50}, "reason", 0.15)["verdict"] == "pass"   # exactly 0.15 m
    assert vd.accept_low({**row, "bias_m": -0.50}, "reason", 0.1496)["verdict"] == "fail"  # cap not rounded up
    for bad in (float("nan"), 0, -0.1, "invalid", "0.15", True, None):   # None: an explicit null
        r = vd.accept_low({**row, "bias_m": -0.36}, "reason", bad)
        assert r["verdict"] == "fail" and "not a positive number" in r["reasons"][-1]
    tight = vd.accept_low({**row, "bias_m": -0.501}, "reason", 0.15)
    assert tight["verdict"] == "fail" and tight["reasons"][-1].startswith("more than 0.150 m below")
    # A cap above the global one is broken config: the gauge keeps its fail,
    # even where the global cap would pass it. A huge integer is compared, not
    # converted (no OverflowError, no error row).
    for big in (0.501, 2.0, 10 ** 400):
        r = vd.accept_low({**row, "bias_m": -0.40}, "reason", big)
        assert r["verdict"] == "fail" and "not a positive number up to 0.5 m" in r["reasons"][-1]
    assert vd.accept_low({**row, "bias_m": -0.85}, "reason", 0.5)["verdict"] == "pass"


def test_validate_region_applies_accept_low(monkeypatch, tmp_path):
    t = hours(30)
    obs = tide(t)

    class Model:
        def series(self, gauge, sep, start, end):
            off = {"low": -0.6, "high": +0.3}[gauge["id"]]
            return {"t": t, "v": obs + off, "sep": 0.0, "lat": 48.0, "lon": -4.5, "km": 0.5}

    monkeypatch.setattr(vd, "_download", lambda url, path: str(tmp_path / "x"))
    monkeypatch.setattr(vd, "_verify_sha256", lambda path, sha: None)
    monkeypatch.setattr(vd, "read_separation", lambda path: None)
    monkeypatch.setattr(vd, "model_for", lambda grid, cache, *args, **kwargs: Model())
    monkeypatch.setattr(gauge_obs, "observations", lambda g, s, e, c: (t, obs, set()))
    monkeypatch.setattr(msl_lat_surface, "source_names", lambda s, la, lo: ["france"])
    monkeypatch.setattr(msl_lat_surface, "separation", lambda s, la, lo: np.array([3.0]))
    start = vd.datetime(2026, 1, 1, tzinfo=vd.timezone.utc)
    end = start + vd.timedelta(days=30)
    grid = {"region_id": "r", "filename": "f", "sha256": "s"}
    gauges = [{"id": "low", "source": "cmems_insitu", "use": True, "accept_low": "a sourced reason here"},
              {"id": "high", "source": "cmems_insitu", "use": True, "accept_low": "a sourced reason here"}]
    verdict, rows = vd.validate_region(grid, gauges, None, start, end, str(tmp_path))
    assert rows[0]["verdict"] == "pass" and rows[0]["accepted_low"]
    assert rows[1]["verdict"] == "fail"  # too much water is never accepted
    assert verdict == "fail"
    verdict, rows = vd.validate_region(grid, gauges[:1], None, start, end, str(tmp_path))
    assert verdict == "pass"
    # A reason that cites a NOAA OFS offset never applies here.
    ofs = [{**gauges[0], "accept_low_offset_m": 1.0}]
    verdict, rows = vd.validate_region(grid, ofs, None, start, end, str(tmp_path))
    assert verdict == "fail" and "only applies to NOAA OFS" in rows[0]["reasons"][-1]


def test_cmems_series_uses_the_gauges_max_km(monkeypatch):
    # The only cell with a separation is ~4.2 km east of the gauge (Ullapool).
    la = np.round(np.arange(57.85, 57.95, 0.0135), 4)
    lo = np.round(np.arange(-5.30, -5.00, 0.025), 4)
    values = np.full((la.size, lo.size), np.nan)
    j = int(np.argmin(abs(la - 57.8955)))
    i = int(np.argmin(abs(lo - (-5.1568 + 4.2 / (111.2 * np.cos(np.radians(57.8955)))))))
    values[j, i] = 3.0
    t = hours(2)
    asked = {}

    def box(self, lat, lon, start, end, half_deg=0.1):
        asked["half_deg"] = half_deg
        return t, la, lo, np.zeros((t.size, la.size, lo.size))

    monkeypatch.setattr(vd.Cmems, "box", box)
    c = vd.Cmems.__new__(vd.Cmems)
    gauge = {"id": "Ullapool", "lat": 57.8955, "lon": -5.1568}
    assert c.series(gauge, (la, lo, values), None, None) is None
    got = c.series({**gauge, "max_km": 5}, (la, lo, values), None, None)
    assert got is not None and got["sep"] == 3.0 and 3.5 < got["km"] < 5
    assert asked["half_deg"] * 111.2 * np.cos(np.radians(57.9)) >= 5


def test_max_km_per_gauge():
    lats, lons = np.array([57.0, 57.0135]), np.array([-5.0, -4.975])
    default = vd.max_km(lats, lons)
    assert default >= vd.MAX_KM and vd.max_km(lats, lons, {"id": "X"}) == default
    assert vd.max_km(lats, lons, {"max_km": 5}) == max(5.0, default)
    assert vd.max_km(lats, lons, {"max_km": default + 3}) == default + 3
    # never narrower than the grid's own radius
    assert vd.max_km(lats, lons, {"max_km": 0.1}) == default


def test_score_no_data_on_low_coverage():
    s = _score(0.0, drop=0.7)
    assert s["verdict"] == "no data"


def test_region_verdict():
    p, f, n = {"verdict": "pass"}, {"verdict": "fail"}, {"verdict": "no data"}
    assert vd.region_verdict([p, p, p, n], 4) == "pass"
    assert vd.region_verdict([p, f, p], 3) == "fail"
    assert vd.region_verdict([p, n, n], 3).startswith("too few")
    assert vd.region_verdict([p], 1) == "pass"
    assert vd.region_verdict([n], 1) == "no data"


# ---------------------------------------------------------------------------
# gauge readers
# ---------------------------------------------------------------------------

def test_despike_keeps_a_big_tide_and_drops_a_spike():
    t = np.arange(0, 3 * 86400, 600.0)
    v = tide(t, amp=3.5)
    v[100] += 0.8
    v[200] -= 0.5
    tt, vv = gauge_obs.despike(t, v)
    assert tt.size == t.size - 2
    assert t[100] not in tt and t[200] not in tt


def test_drop_stuck_removes_a_flat_run_only():
    t = np.arange(0, 48 * 3600, 3600.0)
    v = tide(t)
    v[10:14] = 5.68  # 3 h of one value
    v[30:32] = 2.0  # 1 h: a slack water can repeat a reading
    tt, vv = gauge_obs.drop_stuck(t, v)
    assert tt.size == t.size - 4
    assert 5.68 not in vv and list(vv).count(2.0) >= 2


def test_drop_gross_removes_a_ceiling_but_keeps_a_surge():
    t = np.arange(0, 30 * 86400, 3600.0)
    v = tide(t, amp=0.5, msl=1.0)
    v[100:110] = 5.683 + np.linspace(0, 0.001, 10)  # Mare, Nov 2026
    v[300:320] += 1.2  # a surge
    tt, vv = gauge_obs.drop_gross(t, v)
    assert tt.size == t.size - 10
    assert vv.max() < 3.0


def test_bin_mean_only_for_fast_gauges():
    t = np.arange(0, 3600, 60.0)
    tb, vb = gauge_obs.bin_mean(t, np.arange(t.size, dtype=float))
    assert tb.size == 6 and tb[0] == 300 and vb[0] == pytest.approx(4.5)
    th = np.arange(0, 10 * 3600, 3600.0)
    assert gauge_obs.bin_mean(th, th)[0] is th


def test_parse_shom():
    t, v = gauge_obs.parse_shom({"data": [
        {"idstation": 659, "idsource": 1, "value": 1.4691, "timestamp": "2026/12/15 00:00:00"},
        {"idstation": 659, "idsource": 1, "value": None, "timestamp": "2026/12/15 01:00:00"}]})
    assert t[0] == 1797292800.0 and v[0] == pytest.approx(1.4691) and np.isnan(v[1])


def test_read_insitu_file_keeps_good_samples(tmp_path):
    netCDF4 = pytest.importorskip("netCDF4")
    path = tmp_path / "tg.nc"
    with netCDF4.Dataset(path, "w") as ds:
        ds.createDimension("TIME", 4)
        ds.createDimension("DEPTH", 1)
        tv = ds.createVariable("TIME", "f8", ("TIME",))
        tv.units = "days since 1950-01-01T00:00:00Z"
        tv[:] = 27737.0 + np.arange(4) / 24  # 2025-12-10
        s = ds.createVariable("SLEV", "f4", ("TIME", "DEPTH"), fill_value=-99999.0)
        s.sea_level_datum = "Admiralty Chart Datum"
        s[:, 0] = [1.0, 2.0, 3.0, 4.0]
        q = ds.createVariable("SLEV_QC", "i1", ("TIME", "DEPTH"))
        q[:, 0] = [1, 4, 1, 0]
    t, v, datum = gauge_obs.read_insitu_file(path.read_bytes())
    assert datum == "Admiralty Chart Datum"
    assert list(v) == [1.0, 3.0]
    assert t[1] - t[0] == pytest.approx(2 * 3600)


def test_read_insitu_file_takes_the_depth_level_with_data(tmp_path):
    # DGT files (Cascais, Lagos) have SLEV on DEPTH -3, 0, 5 m, data only at 0.
    netCDF4 = pytest.importorskip("netCDF4")
    path = tmp_path / "tg.nc"
    with netCDF4.Dataset(path, "w") as ds:
        ds.createDimension("TIME", 3)
        ds.createDimension("DEPTH", 3)
        tv = ds.createVariable("TIME", "f8", ("TIME",))
        tv.units = "days since 1950-01-01T00:00:00Z"
        tv[:] = 27737.0 + np.arange(3) / 24
        s = ds.createVariable("SLEV", "f4", ("TIME", "DEPTH"), fill_value=-99999.0)
        s.sea_level_datum = "Geodetic Datum"
        s[:, 1] = [0.3, 0.4, 0.5]
        q = ds.createVariable("SLEV_QC", "i1", ("TIME", "DEPTH"), fill_value=-127)
        q[:, 1] = [1, 1, 4]
    t, v, datum = gauge_obs.read_insitu_file(path.read_bytes())
    assert datum == "Geodetic Datum"
    assert v.tolist() == pytest.approx([0.3, 0.4])


@pytest.mark.parametrize("layout", ["no qc", "1-D qc", "tie", "time qc", "qc on one level"])
def test_read_insitu_file_depth_levels_other_layouts(tmp_path, layout):
    netCDF4 = pytest.importorskip("netCDF4")
    path = tmp_path / "tg.nc"
    with netCDF4.Dataset(path, "w") as ds:
        ds.createDimension("TIME", 3)
        ds.createDimension("DEPTH", 2)
        ds.createDimension("ONE", 1)
        tv = ds.createVariable("TIME", "f8", ("TIME",))
        tv.units = "days since 1950-01-01T00:00:00Z"
        tv[:] = 27737.0 + np.arange(3) / 24
        s = ds.createVariable("SLEV", "f4", ("TIME", "DEPTH"), fill_value=-99999.0)
        if layout == "tie":
            s[:, 0] = [1.0, 2.0, 3.0]  # column 0 wins a tie
            s[:, 1] = [7.0, 8.0, 9.0]
        else:
            s[:, 1] = [0.3, 0.4, 0.5]
        if layout == "1-D qc":
            q = ds.createVariable("SLEV_QC", "i1", ("TIME",))
            q[:] = [1, 1, 4]
        if layout == "qc on one level":
            q = ds.createVariable("SLEV_QC", "i1", ("TIME", "ONE"))
            q[:, 0] = [1, 4, 1]
        if layout == "time qc":  # column 1 has more samples, but at bad times
            s[:, 0] = [1.0, np.nan, np.nan]
            tq = ds.createVariable("TIME_QC", "i1", ("TIME",))
            tq[:] = [1, 4, 4]
    _, v, _ = gauge_obs.read_insitu_file(path.read_bytes())
    want = {"no qc": [0.3, 0.4, 0.5], "1-D qc": [0.3, 0.4], "tie": [1.0, 2.0, 3.0], "time qc": [1.0],
            "qc on one level": [0.3, 0.5]}[layout]
    assert v.tolist() == pytest.approx(want)


def test_discover_keeps_hand_edits():
    import discover_gauges
    prev = {"id": "X", "use": True, "to_chart_datum_m": 2.0, "reason": "offset = ...",
            "accept_low": "a sourced reason", "accept_low_max_m": 0.15, "accept_low_offset_m": 1.7,
            "max_km": 5}
    g = discover_gauges.keep_hand_edits({"id": "X", "use": False, "to_chart_datum_m": 0.0,
                                         "reason": "drafted"}, prev)
    assert {k: g[k] for k in discover_gauges.HAND_KEYS} == {k: prev[k] for k in discover_gauges.HAND_KEYS}
    g = discover_gauges.keep_hand_edits({"id": "X", "use": False, "to_chart_datum_m": 0.0, "reason": "drafted",
                                         "accept_low": "stale", "max_km": 9}, {"id": "X", "use": True,
                                                                               "to_chart_datum_m": 0.0})
    assert "reason" not in g and "accept_low" not in g and "max_km" not in g and g["use"] is True


# ---------------------------------------------------------------------------
# ARCO chunk reader
# ---------------------------------------------------------------------------

def test_cmems_box_assembles_chunks_and_treats_missing_as_nan(monkeypatch):
    numcodecs = pytest.importorskip("numcodecs")
    blosc = {"id": "blosc", "cname": "lz4", "clevel": 5, "shuffle": 1, "blocksize": 0}
    nt, nj, ni, ct, cj, ci = 10, 6, 5, 4, 4, 4
    lat = np.linspace(50, 50.5, nj).astype("<f4")
    lon = np.linspace(-5, -4.6, ni).astype("<f4")
    time = (1.8e9 + HOUR * np.arange(nt)).astype("<f8")
    zos = (np.arange(nt * nj * ni).reshape(nt, nj, ni) % 3000).astype("<i2")
    meta = {"metadata": {
        "zos/.zarray": {"chunks": [ct, cj, ci], "shape": [nt, nj, ni], "dtype": "<i2",
                        "compressor": blosc, "fill_value": -32768, "filters": None, "order": "C"},
        "zos/.zattrs": {"scale_factor": 0.001, "add_offset": 0.0, "missing_value": -32768},
        "time/.zattrs": {"units": "seconds since 1970-01-01T00:00:00+00:00"},
    }}
    store = {}
    for name, a in (("latitude", lat), ("longitude", lon), ("time", time)):
        meta["metadata"][f"{name}/.zarray"] = {"chunks": [a.size], "shape": [a.size], "dtype": a.dtype.str,
                                               "compressor": blosc, "fill_value": "NaN", "filters": None}
        store[f"{name}/0"] = numcodecs.get_codec(blosc).encode(a.tobytes())
    for kt in range(3):
        for kj in range(2):
            for ki in range(2):
                if (kt, kj, ki) == (0, 1, 1):
                    continue  # all land: the store has no such chunk
                c = np.full((ct, cj, ci), -32768, dtype="<i2")
                part = zos[kt * ct:(kt + 1) * ct, kj * cj:(kj + 1) * cj, ki * ci:(ki + 1) * ci]
                c[:part.shape[0], :part.shape[1], :part.shape[2]] = part
                store[f"zos/{kt}.{kj}.{ki}"] = numcodecs.get_codec(blosc).encode(c.tobytes())
    store[".zmetadata"] = json.dumps(meta).encode()

    monkeypatch.setattr(vd, "arco_url", lambda source_id: "mem://")
    monkeypatch.setattr(vd, "centre_means", lambda times, dataset_id: times)
    monkeypatch.setattr(vd.Cmems, "_get", lambda self, key: store.get(key))
    c = vd.Cmems("cmems_nws")
    from datetime import datetime, timezone
    start = datetime.fromtimestamp(time[2], timezone.utc)
    end = datetime.fromtimestamp(time[9], timezone.utc)  # exclusive
    t, la, lo, v = c.box(50.25, -4.8, start, end, half_deg=1.0)
    assert list(t) == list(time[2:9])
    want = zos[2:9].astype(float) * 0.001
    want[0:2, 4:, 4:] = np.nan  # chunk (0, 1, 1) holds times 0..3
    assert np.allclose(v, want, equal_nan=True)


# ---------------------------------------------------------------------------
# surface source and the committed gauge list
# ---------------------------------------------------------------------------

def test_surface_source_names():
    _, grids = msl_lat_surface.read(SURFACE)
    names = msl_lat_surface.source_names(grids, [48.38, 50.36, -22.24], [-4.50, -4.14, 166.42])
    assert list(names) == ["france", "eot20", "ram"]


# A gauge used on a local datum needs an offset with its source: the reason is
# "offset = <what the offset is>, <source>", where <what> is at least three words
# that don't say the offset is unknown, and <source> is a network that publishes
# offsets for that datum (only the text up to the source is checked). Add a
# source here when a new one is used, so that a typo or a source copied from
# another network fails. This checks the form, not the value or station number.
REDMAR = re.compile(r"\bPuertos del Estado REDMAR report GLOB_\d_\d_\d{4}\b")
INSTITUTO_HIDROGRAFICO = re.compile(r"\bInstituto Hidrografico, ZH note 2023\b")
MARINE_INSTITUTE = re.compile(r"\bMarine Institute ERDDAP (IrishNationalTideGaugeNetwork|imiTidePrediction)\b")
NLLAT2018 = re.compile(r"\bNSGI NLGEO2018 minus NLLAT2018\b")
OFFSET_SOURCES = {
    "NAP": (NLLAT2018,),
    "Harbour Local Datum": (REDMAR,),
    "Ordnance Datum Malin Head": (MARINE_INSTITUTE,),
    "Malin Head OSGM15 Ordnance Datum": (MARINE_INSTITUTE,),
    "Geodetic Datum": (INSTITUTO_HIDROGRAFICO,),  # DGT gauges on Cascais 1938
}
NOT_AN_OFFSET = re.compile(r"\b(unknown|not known|needs?|missing|tbd|todo|to be determined|placeholder"
                           r"|pending|unverified|not from)\b|\?", re.IGNORECASE)
# A datum quoted in an excluded gauge's reason, as in "datum 'Harbour Local Datum' needs ...".
QUOTED_DATUM = re.compile(r"\bdatum\s*'(?!s\b)", re.IGNORECASE)  # not the possessive "datum's"
OFFSET_PREFIX = "offset = "
MAX_OFFSET_M = 4.0  # largest real one is 3.0 m (KilrushLough); catches most centimetre slips


def sourced_offset(reason, sources):
    """True if `reason` is "offset = <what>, <source>" with one of `sources`."""
    if not isinstance(reason, str) or not reason.startswith(OFFSET_PREFIX):
        return False
    for p in sources:
        m = p.search(reason)
        if m:
            what = reason[len(OFFSET_PREFIX):m.start()]
            return len(what.split()) >= 3 and not NOT_AN_OFFSET.search(what)
    return False


def gauge_entry_problems(g, to_datum="lat"):
    """What is wrong with one gauges.json entry of a region whose grid goes to
    `to_datum`; [] if it is valid.

    - `datum` names the gauge's datum, `use` is a JSON boolean (required, although
      validate_datum.py defaults it to true), and `to_chart_datum_m` a finite
      number of metres within +-MAX_OFFSET_M.
    - A used gauge on chart datum has offset 0. For a BSCD2000 region (BAL)
      the chart datum is BSCD2000 in any national realisation. (discover_gauges.py keeps a
      hand-set offset when upstream changes the datum, so a stale offset fails.)
    - A used gauge on any other datum needs an offset sourced for that datum
      (see OFFSET_SOURCES); a datum without a listed source can't be used.
    - `accept_low` (a used gauge's reason why a low bias is safe) is a few words;
      `max_km` is a distance in km, at most 10. `accept_low_max_m` (cap on the
      shortfall the reason explains, at most ACCEPT_LOW_MAX_M) and
      `accept_low_offset_m` (NOAA OFS offset the reason cites) only with it.
    - An excluded gauge needs a reason; a datum it quotes as "datum '<name>'" is
      the gauge's own datum.
    """
    problems = []
    use, off, reason = g.get("use"), g.get("to_chart_datum_m"), g.get("reason")
    if "accept_low" in g:
        low = g["accept_low"]
        if not isinstance(low, str) or len(low.split()) < 5:
            problems.append(f"accept_low must give the reason in a few words, not {low!r}")
        if use is not True:
            problems.append("accept_low only on a used gauge")
    for key in ("accept_low_max_m", "accept_low_offset_m"):
        if key in g:
            x = g[key]
            if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
                problems.append(f"{key} must be a number of metres, not {x!r}")
            elif key == "accept_low_max_m" and not 0 < x <= vd.ACCEPT_LOW_MAX_M:
                problems.append(f"accept_low_max_m must be in (0, {vd.ACCEPT_LOW_MAX_M}], not {x!r}")
            if "accept_low" not in g:
                problems.append(f"{key} only with accept_low")
    if "max_km" in g:
        mk = g["max_km"]
        if isinstance(mk, bool) or not isinstance(mk, (int, float)) or not 0 < mk <= 10:
            problems.append(f"max_km must be a distance in km (0-10], not {mk!r}")
    datum = g.get("datum") or ""
    if not isinstance(datum, str) or not datum.strip():
        problems.append("datum is missing")
        datum = ""
    if not isinstance(use, bool):
        problems.append(f"use must be true or false, not {use!r}")
    if (isinstance(off, bool) or not isinstance(off, (int, float)) or not math.isfinite(off)
            or abs(off) > MAX_OFFSET_M):
        problems.append(f"to_chart_datum_m must be a number of metres, not {off!r}")
        off = None
    if reason is not None and not isinstance(reason, str):
        problems.append(f"reason must be text, not {reason!r}")
        reason = ""
    elif isinstance(reason, str) and not reason.strip():
        problems.append("reason is empty")
    if use is True:
        name = datum.strip().lower()
        if to_datum == "bscd2000":
            on_cd = gauge_obs.is_bscd2000(datum)
        else:
            on_cd = (name in gauge_obs.CHART_DATUM_NAMES or name == "zero_hydrographique"
                     or (g.get("source") == "coops" and name in gauge_obs.COOPS_CHART_DATUMS)
                     or (g.get("source") == "kartverket" and name == "lat" == to_datum))
        if not on_cd and not sourced_offset(reason, OFFSET_SOURCES.get(datum, ())):
            problems.append(f"datum {datum!r} is not chart datum: the reason must be "
                            f"'offset = <what>, <source>', not {reason!r}")
        elif on_cd and off:
            problems.append(f"offset {off} on a chart-datum gauge must be 0")
    elif use is False:
        if reason is None:
            problems.append("an excluded gauge needs a reason")
        else:
            # Drop the quotes of the gauge's own datum; any quote left names another one.
            own = re.compile(r"\bdatum\s*'" + re.escape(datum) + r"'(?![A-Za-z])", re.IGNORECASE)
            rest = own.sub("", reason) if datum else reason
            if QUOTED_DATUM.search(rest):
                problems.append(f"reason {reason!r} quotes a datum other than the gauge's {datum!r}")
    return problems


OFS_REGIONS = set(__import__("generate_ofs_gribs").MODELS)


def test_gauge_list_covers_the_separation_grids():
    with open(GAUGES) as f:
        regions = json.load(f)["regions"]
    grids = {g["region_id"] for g in datum_separation.load()["grids"]}
    assert grids <= set(regions)
    for rid, gauges in regions.items():
        ids = [g["id"] for g in gauges]
        assert len(ids) == len(set(ids)), rid
        to_datum = "bscd2000" if rid in cmems_bal.REGIONS else "lat"
        for g in gauges:
            assert g["source"] in gauge_obs.READERS, (rid, g["id"])
            # Only validate_ofs.py checks a cited NOAA OFS offset.
            assert "accept_low_offset_m" not in g or rid in OFS_REGIONS, (rid, g["id"])
            assert gauge_entry_problems(g, to_datum) == [], (rid, g["id"])


GOOD_LOCAL = {"id": "X", "datum": "Harbour Local Datum", "to_chart_datum_m": 0.07, "use": True,
              "reason": "offset = IHM chart datum vs cero REDMAR, Puertos del Estado REDMAR "
                        "report GLOB_2_3_3114 (2019), datum diagram 2013"}
NEEDS = "datum 'Harbour Local Datum' needs an offset to chart datum"
EXCLUDED = {"id": "X", "datum": "Harbour Local Datum", "to_chart_datum_m": 0.0, "use": False,
            "reason": NEEDS}


@pytest.mark.parametrize("entry", [
    GOOD_LOCAL,
    {**GOOD_LOCAL, "to_chart_datum_m": 0.0},  # a sourced zero offset (LangosteiraTG)
    {**GOOD_LOCAL, "reason": GOOD_LOCAL["reason"] + " (needs a recheck in 2027)"},
    {"id": "X", "datum": "Admiralty Chart Datum", "to_chart_datum_m": 0.0, "use": True},
    {"id": "X", "datum": "zero_hydrographique", "msl_above_cd_m": None, "to_chart_datum_m": 0.0, "use": True},
    {"id": "X", "datum": " ZERO_HYDROGRAPHIQUE ", "to_chart_datum_m": 0.0, "use": True},
    {"id": "X", "datum": "Ordnance Datum Malin Head", "to_chart_datum_m": 2.949, "use": True,
     "reason": "offset = LAT - OD Malin from Marine Institute ERDDAP IrishNationalTideGaugeNetwork"},
    {"id": "X", "datum": "Malin Head OSGM15 Ordnance Datum", "to_chart_datum_m": 0.89, "use": True,
     "reason": "offset = LAT - OD Malin from Marine Institute ERDDAP imiTidePrediction at this site"},
    EXCLUDED,
    {"id": "X", "datum": "Geodetic Datum", "to_chart_datum_m": 2.0, "use": True,
     "reason": "offset = ZH 2.00 m below NMA Cascais 1938, Instituto Hidrografico, ZH note 2023"},
    {"id": "X", "datum": "chart datum", "to_chart_datum_m": 0.0, "use": True,
     "accept_low": "ZH below LAT on this coast, per the source", "max_km": 5},
    {**EXCLUDED, "datum": "unknown", "reason": "datum 'unknown' needs an offset to chart datum"},
    {"id": "X", "datum": "chart datum", "to_chart_datum_m": 0.0, "use": False, "reason": "state OLD"},
    {"id": "X", "datum": "chart datum", "to_chart_datum_m": 0.0, "use": False,
     "reason": "offset not required; drying harbour the model does not resolve"},
    {"id": "X", "datum": "chart datum", "to_chart_datum_m": 0.0, "use": False,
     "reason": "offset is documented; sensor replacement required"},
    {**EXCLUDED, "reason": NEEDS + "."},
    {**EXCLUDED, "reason": "The datum's offset is not documented"},
    {**EXCLUDED, "datum": "King's Datum", "reason": "datum 'King's Datum' needs an offset to chart datum"},
    {**EXCLUDED, "datum": "Mariners' Datum", "reason": "datum 'Mariners' Datum' needs an offset to chart datum"},
])
def test_gauge_entry_valid(entry):
    assert gauge_entry_problems(entry) == []


@pytest.mark.parametrize("entry, problem", [
    # A reason that says the offset is missing is not an offset (CodeRabbit on #65).
    ({**GOOD_LOCAL, "to_chart_datum_m": 0.0, "reason": NEEDS}, "not chart datum"),
    ({**GOOD_LOCAL, "reason": ""}, "reason is empty"),
    ({**GOOD_LOCAL, "reason": "   "}, "reason is empty"),
    ({k: v for k, v in GOOD_LOCAL.items() if k != "reason"}, "not chart datum"),
    ({**GOOD_LOCAL, "reason": "ofset" + GOOD_LOCAL["reason"][6:]}, "not chart datum"),
    ({**GOOD_LOCAL, "reason": "offset = IHM chart datum vs cero, Puertos del Estado REDMR report GLOB_2_3_3114"},
     "not chart datum"),
    ({**GOOD_LOCAL, "reason": "offset = IHM chart datum vs cero, Puertos del Estado REDMAR report GLOB_2_3_311"},
     "not chart datum"),
    ({**GOOD_LOCAL, "reason": "offset = Puertos del Estado REDMAR report GLOB_2_3_3114"}, "not chart datum"),
    ({**GOOD_LOCAL, "reason": "offset = from somewhere"}, "not chart datum"),
    ({**GOOD_LOCAL, "reason": "offset = to be determined, Puertos del Estado REDMAR report GLOB_2_3_3114"},
     "not chart datum"),
    ({**GOOD_LOCAL, "reason": "offset = not known yet, see Puertos del Estado REDMAR report GLOB_2_3_3114"},
     "not chart datum"),
    ({**GOOD_LOCAL, "reason": "offset = LAT - OD Malin from Marine Institute ERDDAP IrishNationalTideGaugeNetwork"},
     "not chart datum"),  # a source for another datum
    ({**GOOD_LOCAL, "reason": "offset = IHM chart datum not from Puertos del Estado REDMAR report GLOB_2_3_3114"},
     "not chart datum"),
    ({**GOOD_LOCAL, "to_chart_datum_m": None}, "metres"),
    ({**GOOD_LOCAL, "accept_low": ""}, "accept_low must"),
    ({**GOOD_LOCAL, "accept_low": "ok"}, "accept_low must"),
    ({**EXCLUDED, "accept_low": "a reason of a few words here"}, "only on a used gauge"),
    ({**GOOD_LOCAL, "max_km": 50}, "max_km must"),
    ({**GOOD_LOCAL, "max_km": "5"}, "max_km must"),
    ({**GOOD_LOCAL, "datum": "Geodetic Datum"}, "not chart datum"),  # REDMAR is not a source for it
    ({**GOOD_LOCAL, "to_chart_datum_m": True}, "metres"),
    ({**GOOD_LOCAL, "to_chart_datum_m": float("inf")}, "metres"),
    ({**GOOD_LOCAL, "reason": 5}, "must be text"),
    ({**GOOD_LOCAL, "to_chart_datum_m": "0.07"}, "metres"),
    ({**GOOD_LOCAL, "to_chart_datum_m": float("nan")}, "metres"),
    ({**GOOD_LOCAL, "to_chart_datum_m": 7}, "metres"),  # cm or a slip, not m
    ({**GOOD_LOCAL, "use": "true"}, "use must be"),
    ({**GOOD_LOCAL, "use": "false"}, "use must be"),  # a truthy string would be used
    ({k: v for k, v in GOOD_LOCAL.items() if k != "use"}, "use must be"),
    ({**GOOD_LOCAL, "datum": None}, "datum is missing"),
    ({**GOOD_LOCAL, "datum": " "}, "datum is missing"),
    ({"id": "X", "datum": "Admiralty Chart Datum", "to_chart_datum_m": 0.4, "use": True}, "must be 0"),
    # Bilbao after upstream relabels it "chart datum 2025": the old offset is stale.
    ({**GOOD_LOCAL, "datum": "chart datum 2025"}, "must be 0"),
    ({"id": "X", "datum": "Admiralty Chart Datm", "to_chart_datum_m": 0.0, "use": True}, "not chart datum"),
    ({k: v for k, v in EXCLUDED.items() if k != "reason"}, "needs a reason"),
    ({**EXCLUDED, "reason": ""}, "reason is empty"),
    ({**EXCLUDED, "reason": None}, "needs a reason"),
    ({**EXCLUDED, "reason": NEEDS.replace("Harbour", "Harbor")}, "quotes a datum"),
    ({**EXCLUDED, "reason": "Datum 'Harbour Local' Needs an offset"}, "quotes a datum"),
    ({**EXCLUDED, "reason": "datum  'Geodetic Datum' needs an offset to chart datum"}, "quotes a datum"),
    ({**EXCLUDED, "reason": "datum 'Geodetic Datum': needs an offset to chart datum"}, "quotes a datum"),
    ({**EXCLUDED, "reason": "datum'Geodetic Datum' needs an offset"}, "quotes a datum"),
    ({**EXCLUDED, "reason": "datum 'Harbour Local Datum's predecessor' needs an offset"}, "quotes a datum"),
    ({**EXCLUDED, "reason": "datum 'Geodetic Datum' needs offset to chart datum"}, "quotes a datum"),
    ({**EXCLUDED, "reason": "datum 'Geodetic Datum' needs an offset to chart datum; no offset available"},
     "quotes a datum"),
])
def test_gauge_entry_invalid(entry, problem):
    problems = gauge_entry_problems(entry)
    assert any(problem in p for p in problems), (problem, problems)


def test_cf_seconds():
    assert vd.cf_seconds([0, 1], "seconds since 1970-01-01T00:00:00+00:00").tolist() == [0, 1]
    assert vd.cf_seconds([24.0], "hours since 1950-01-01")[0] == -631065600.0
    assert vd.cf_seconds([1], "days since 1950-01-01 00:00:00")[0] == -631065600.0
    with pytest.raises(ValueError):
        vd.cf_seconds([1], "months since 1950-01-01")


def test_centre_means():
    t = np.array([0.0, 3600.0])
    assert vd.centre_means(t, "cmems_mod_ibi_phy_anfc_0.027deg-2D_PT1H-m").tolist() == [1800, 5400]
    assert vd.centre_means(t + 1800, "x_PT1H-m").tolist() == [1800, 5400]
    assert vd.centre_means(t, "cmems_mod_nws_phy-ssh_anfc_1.5km-2D_PT1H-i").tolist() == [0, 3600]


def test_datum_mismatch_flags_an_upstream_change_only():
    g = {"datum": "Admiralty Chart Datum"}
    assert vd.datum_mismatch(g, {"Admiralty Chart Datum"}) is None
    assert vd.datum_mismatch(g, {"admiralty chart datum "}) is None
    assert vd.datum_mismatch(g, set()) is None
    assert "Ordnance" in vd.datum_mismatch(g, {"Ordnance Datum Newlyn"})
    assert vd.datum_mismatch(g, {"Admiralty Chart Datum", "Ordnance Datum Newlyn"})


def test_cached_refetches_only_after_max_age(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(gauge_obs, "_get", lambda url, timeout=120: calls.append(url) or b"new")
    path = tmp_path / "insitu" / "x.txt"
    path.parent.mkdir()
    path.write_bytes(b"old")
    assert gauge_obs._cached("u", str(tmp_path), "insitu/x.txt") == b"old"
    assert gauge_obs._cached("u", str(tmp_path), "insitu/x.txt", max_age_s=3600) == b"old"
    os.utime(path, (0, 0))
    assert gauge_obs._cached("u", str(tmp_path), "insitu/x.txt", max_age_s=3600) == b"new"
    assert path.read_bytes() == b"new" and calls == ["u"]
    assert not [p for p in path.parent.iterdir() if p.suffix == ".tmp"]


def test_verify_sha256_rejects_mismatched_separation_file(tmp_path):
    import hashlib
    p = tmp_path / "grid.grb2"
    p.write_bytes(b"sep-bytes")
    digest = hashlib.sha256(b"sep-bytes").hexdigest()
    vd._verify_sha256(str(p), digest)
    with pytest.raises(RuntimeError, match="sha256"):
        vd._verify_sha256(str(p), "0" * 64)


@pytest.mark.parametrize("column_line", [
    "# product_id,file_name,geospatial_lat_min,geospatial_lat_max,parameters",  # IBI, NWS
    "#catalog_id,file_name,geospatial_lat_min,geospatial_lat_max,parameters",  # MED
])
def test_insitu_index_reads_either_column_line(monkeypatch, column_line):
    body = "\n".join(["#Title : in-situ files catalog", column_line,
                      "COP-MO-01,P/monthly/TG/202611/X_TS_TG_A_202611.nc,1.0,1.0, SLEV TEMP"])
    monkeypatch.setattr(gauge_obs, "_cached", lambda *a, **k: body.encode())
    rows = gauge_obs.insitu_index("MED", "monthly")
    assert [r["file_name"] for r in rows] == ["P/monthly/TG/202611/X_TS_TG_A_202611.nc"]
    assert rows[0]["parameters"].split() == ["SLEV", "TEMP"]


def test_insitu_files_are_cached_per_product(monkeypatch):
    from datetime import datetime, timezone
    names = []
    monkeypatch.setattr(gauge_obs, "insitu_index", lambda product, kind, cache_dir=None: [
        {"file_name": f"{product}/latest/20261201/XX_TS_TG_AlgecirasTG_20261201.nc"}])
    monkeypatch.setattr(gauge_obs, "_cached", lambda url, cache_dir, name, *a: names.append(name) or b"")
    monkeypatch.setattr(gauge_obs, "read_insitu_file", lambda data: ([], [], None))
    day = datetime(2026, 12, 1, tzinfo=timezone.utc)
    for product in ("IBI", "MED"):
        try:
            gauge_obs.cmems_insitu({"product": product, "platform": "XX_TS_TG_AlgecirasTG"},
                                   day, day.replace(hour=12), "/c")
        except Exception:
            pass  # no data is fine here; only the cache names matter
    assert names == ["insitu/IBI/XX_TS_TG_AlgecirasTG_20261201.nc",
                     "insitu/MED/XX_TS_TG_AlgecirasTG_20261201.nc"]

@pytest.mark.parametrize("extra, want", [
    ({"accept_low_max_m": 0.15, "accept_low_offset_m": 1.732}, None),
    ({"accept_low_max_m": True}, "accept_low_max_m must be a number"),
    ({"accept_low_max_m": float("nan")}, "accept_low_max_m must be a number"),
    ({"accept_low_max_m": "0.15"}, "accept_low_max_m must be a number"),
    ({"accept_low_max_m": 0}, "accept_low_max_m must be in"),
    ({"accept_low_max_m": 0.6}, "accept_low_max_m must be in"),
    ({"accept_low_offset_m": False}, "accept_low_offset_m must be a number"),
    ({"accept_low_offset_m": float("inf")}, "accept_low_offset_m must be a number"),
])
def test_gauge_entry_accept_low_limits(extra, want):
    base = {"id": "X", "datum": "MLLW", "use": True, "to_chart_datum_m": 0.0, "source": "coops",
            "accept_low": "chart datum offset below the datum sheet value"}
    problems = gauge_entry_problems({**base, **extra})
    assert problems == [] if want is None else any(p.startswith(want) for p in problems), problems
    if want is None:
        no_reason = {k: v for k, v in {**base, **extra}.items() if k != "accept_low"}
        assert sum("only with accept_low" in p for p in gauge_entry_problems(no_reason)) == 2


def test_a_rejected_datum_fails_the_gauge_and_an_outage_does_not(monkeypatch, tmp_path):
    t = hours(30)
    obs = tide(t)

    class Model:
        def series(self, gauge, sep, start, end):
            return {"t": t, "v": obs, "sep": 0.0, "lat": 60.0, "lon": 5.0, "km": 0.5}

    def observations(g, s, e, c):
        if g["id"] == "cd":
            raise gauge_obs.DatumRejected("Kartverket answered on 'CD', not LAT")
        if g["id"] == "down":
            raise OSError("timed out")
        return t, obs, set()

    monkeypatch.setattr(vd, "_download", lambda url, path: str(tmp_path / "x"))
    monkeypatch.setattr(vd, "_verify_sha256", lambda path, sha: None)
    monkeypatch.setattr(vd, "read_separation", lambda path: None)
    monkeypatch.setattr(vd, "model_for", lambda grid, cache, *args, **kwargs: Model())
    monkeypatch.setattr(gauge_obs, "observations", observations)
    monkeypatch.setattr(msl_lat_surface, "source_names", lambda s, la, lo: ["norway"])
    monkeypatch.setattr(msl_lat_surface, "separation", lambda s, la, lo: np.array([1.0]))
    start = vd.datetime(2026, 1, 1, tzinfo=vd.timezone.utc)
    end = start + vd.timedelta(days=30)
    grid = {"region_id": "r", "filename": "f", "sha256": "s"}
    gauges = [{"id": i, "source": "kartverket", "use": True} for i in ("a", "b", "c", "down")]
    verdict, rows = vd.validate_region(grid, gauges, None, start, end, str(tmp_path))
    assert verdict == "pass" and rows[3]["verdict"] == "error"
    verdict, rows = vd.validate_region(grid, gauges + [{"id": "cd", "source": "kartverket", "use": True}],
                                       None, start, end, str(tmp_path))
    assert verdict == "fail" and rows[4]["verdict"] == "fail" and "not LAT" in rows[4]["reasons"][0]
