# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""DCSM LAT separation (#53): the RWS ddapi20 reader, the DCSM archive reader of
validate_datum.py and the gauge offsets of dcsm_datum_offsets.py."""

import json
import os
from datetime import datetime, timedelta, timezone

import netCDF4
import numpy as np
import pytest

import dcsm_datum_offsets as dco
import gauge_obs
import validate_datum as vd

HERE = os.path.dirname(os.path.abspath(__file__))
UTC = timezone.utc


# --- RWS ddapi20 -------------------------------------------------------------------

def _answer(points, proces="meting", ref="NAP", quality="00"):
    return {"Succesvol": True, "WaarnemingenLijst": [{
        "AquoMetadata": {"ProcesType": proces, "Hoedanigheid": {"Code": ref}},
        "MetingenLijst": [{"Tijdstip": t, "Meetwaarde": {"Waarde_Numeriek": v},
                           "WaarnemingMetadata": {"Kwaliteitswaardecode": quality}} for t, v in points]}]}


def test_parse_rws_keeps_measured_good_values_in_metres():
    a = _answer([("2026-12-01T01:10:00.000+01:00", 152.0), ("2026-12-01T01:00:00.000+01:00", -20.0),
                 ("2026-12-01T01:20:00.000+01:00", 999999999.0)])
    a["WaarnemingenLijst"] += _answer([("2026-12-01T01:30:00.000+01:00", 80.0)], proces="astronomisch")[
        "WaarnemingenLijst"]
    a["WaarnemingenLijst"] += _answer([("2026-12-01T01:40:00.000+01:00", 70.0)], quality="99")[
        "WaarnemingenLijst"]
    t, v, datums = gauge_obs.parse_rws(a)
    assert datums == {"NAP"}
    # sorted, in UTC, the fill value, the astronomical tide and the bad sample left out
    assert list(t) == [datetime(2026, 12, 1, 0, 0, tzinfo=UTC).timestamp(),
                       datetime(2026, 12, 1, 0, 10, tzinfo=UTC).timestamp()]
    assert np.allclose(v, [-0.20, 1.52])


def test_parse_rws_reads_a_time_without_offset_as_utc():
    t, _, _ = gauge_obs.parse_rws(_answer([("2026-12-01T00:10:00", 10.0)]))
    assert list(t) == [datetime(2026, 12, 1, 0, 10, tzinfo=UTC).timestamp()]


def test_parse_rws_without_data_is_empty():
    for answer in ({"Succesvol": False, "Foutmelding": "Geen gegevens"}, [], None):
        t, v, datums = gauge_obs.parse_rws(answer)
        assert t.size == 0 and v.size == 0 and datums == set()


def test_rws_reader_splits_the_window_and_caches(tmp_path, monkeypatch):
    calls = []

    def post(url, body, timeout=240):
        a = datetime.fromisoformat(body["Periode"]["Begindatumtijd"])
        calls.append(body)
        assert body["Locatie"] == {"Code": "vlissingen"}
        meta = body["AquoPlusWaarnemingMetadata"]["AquoMetadata"]
        assert meta["Grootheid"]["Code"] == "WATHTE" and meta["Hoedanigheid"]["Code"] == "NAP"
        return json.dumps(_answer([(a.isoformat(), 100.0), ((a + timedelta(hours=1)).isoformat(), 110.0)])).encode()

    monkeypatch.setattr(gauge_obs, "_post_json", post)
    g = {"code": "vlissingen"}
    start, end = datetime(2026, 8, 1, tzinfo=UTC), datetime(2026, 9, 10, tzinfo=UTC)  # long ago: cached
    t, v, datums = gauge_obs.rws_ddapi(g, start, end, str(tmp_path))
    n = -(-(end - start).days // gauge_obs.RWS_CHUNK_DAYS)
    assert len(calls) == n and t.size == 2 * n and datums == {"NAP"}
    assert np.all(np.diff(t) > 0) and t[0] == start.timestamp()
    gauge_obs.rws_ddapi(g, start, end, str(tmp_path))
    assert len(calls) == n  # the second time from the cache


def test_rws_reader_does_not_cache_errors_or_recent_days(tmp_path, monkeypatch):
    calls = []
    # an empty body (read as no data), then an unsuccessful answer
    answers = iter([b"", json.dumps({"Succesvol": False, "Foutmelding": "x"}).encode()] * 2)

    def post(url, body, timeout=240):
        calls.append(body)
        return next(answers)

    monkeypatch.setattr(gauge_obs, "_post_json", post)
    g = {"code": "vlissingen"}
    old = (datetime(2026, 8, 1, tzinfo=UTC), datetime(2026, 8, 5, tzinfo=UTC))
    for _ in range(2):
        t, _, _ = gauge_obs.rws_ddapi(g, *old, str(tmp_path))  # empty, then unsuccessful
        assert t.size == 0
    assert len(calls) == 2 and not (tmp_path / "rws").exists()
    monkeypatch.setattr(gauge_obs, "_post_json", lambda url, body, timeout=240: json.dumps(
        _answer([(body["Periode"]["Begindatumtijd"], 100.0)])).encode())
    now = datetime.now(UTC).replace(minute=0, second=0, microsecond=0)
    gauge_obs.rws_ddapi(g, now - timedelta(days=12), now - timedelta(days=10), str(tmp_path))  # RWS may still correct it
    assert not (tmp_path / "rws").exists()


def test_rws_reader_empty_window(monkeypatch):
    monkeypatch.setattr(gauge_obs, "_post_json", lambda *a, **k: pytest.fail("no request expected"))
    t, v, datums = gauge_obs.rws_ddapi({"code": "x"}, datetime(2026, 12, 1, tzinfo=UTC),
                                       datetime(2026, 12, 1, tzinfo=UTC))
    assert t.size == 0 and v.size == 0 and datums == set()


def test_rws_reader_is_registered():
    assert gauge_obs.READERS["rws_ddapi"] is gauge_obs.rws_ddapi


# --- DCSM archive reader -----------------------------------------------------------

def _archive(tmp_path, days=2):
    """A 6 x 6 ZUNO-like grid around (53.0, 5.0): open water with a 1 m tide, a pond
    cell next to the gauge, a dike cell at 4 m, land (fill) in one corner."""
    lat = 53.0 + 0.002 * np.arange(6)[:, None] + 0 * np.arange(6)[None, :]
    lon = 5.0 + 0.003 * np.arange(6)[None, :] + 0 * np.arange(6)[:, None]
    with netCDF4.Dataset(tmp_path / "grid.nc", "w") as g:
        g.createDimension("row", 6), g.createDimension("col", 6)
        g.createVariable("lat", "f8", ("row", "col"))[:] = lat
        g.createVariable("lon", "f8", ("row", "col"))[:] = lon
    d0 = datetime(2026, 12, 1, tzinfo=UTC)
    for k in range(days):
        day = d0 + timedelta(days=k)
        path = tmp_path / f"{day:%Y}" / f"dcsm100m_nl_{day:%Y%m%d}.nc"
        path.parent.mkdir(exist_ok=True)
        minutes = (day.timestamp() / 60 + 60 * np.arange(24)).astype(np.int64)
        tide = np.cos(2 * np.pi * minutes / 745.2)
        sep = np.broadcast_to(tide[:, None, None], (24, 6, 6)).copy() + 0.05
        sep[:, 0, 0] = 0.3 + 0.05 * tide   # pond nearest the gauge
        sep[:, 0, 1] = 4.0                 # dike
        sep[:, 5, 5] = np.nan              # land
        with netCDF4.Dataset(path, "w") as ds:
            ds.createDimension("time", None), ds.createDimension("row", 6), ds.createDimension("col", 6)
            ds.createVariable("time", "i8", ("time",))[:] = minutes
            v = ds.createVariable("sep", "i2", ("time", "row", "col"), fill_value=-32767)
            v.scale_factor = 0.001
            v[:] = np.ma.masked_invalid(sep)
    return lat, lon, d0


def test_dcsm_series_takes_the_nearest_open_water_cell(tmp_path):
    lat, lon, d0 = _archive(tmp_path)
    sep_lats = np.arange(52.99, 53.02, 0.0025)
    sep_lons = np.arange(4.99, 5.03, 0.0035)
    sep = (sep_lats, sep_lons, np.full((sep_lats.size, sep_lons.size), 1.5))
    gauge = {"lat": float(lat[0, 0]), "lon": float(lon[0, 0])}
    r = vd.Dcsm(str(tmp_path)).series(gauge, sep, d0, d0 + timedelta(days=2))
    assert r["t"].size == 48 and np.all(np.diff(r["t"]) == 3600)
    # not the pond (0, 0) nor the dike (0, 1): an open-water cell with the tide
    assert (round(r["lat"], 6), round(r["lon"], 6)) not in {(53.0, 5.0), (53.0, 5.003)}
    assert np.std(r["v"]) > 0.6 and abs(np.mean(r["v"]) - 0.05) < 0.1
    assert r["sep"] == 1.5 and r["km"] < 0.5


def test_dcsm_series_window_and_missing_days(tmp_path):
    lat, lon, d0 = _archive(tmp_path, days=1)
    sep_lats = np.arange(52.99, 53.02, 0.0025)
    sep_lons = np.arange(4.99, 5.03, 0.0035)
    sep = (sep_lats, sep_lons, np.full((sep_lats.size, sep_lons.size), 1.5))
    gauge = {"lat": float(lat[2, 2]), "lon": float(lon[2, 2])}
    reader = vd.Dcsm(str(tmp_path))
    r = reader.series(gauge, sep, d0 + timedelta(hours=6), d0 + timedelta(days=3))
    assert r["t"].size == 18 and r["t"][0] == (d0 + timedelta(hours=6)).timestamp()
    assert reader.series(gauge, sep, d0 + timedelta(days=5), d0 + timedelta(days=6)) is None
    far = {"lat": 54.0, "lon": 5.0}
    assert reader.series(far, sep, d0, d0 + timedelta(days=1)) is None


def test_dcsm_needs_an_archive():
    with pytest.raises(ValueError):
        vd.model_for({"currents_source_id": "rws_dcsm", "region_id": "dcsm_wadden"}, None, None)


# --- gauge offsets ------------------------------------------------------------------

def test_sa_series_peaks_at_its_phase():
    # V0(SA) is the sun's mean longitude h: 0 at the March equinox, so with
    # phase g the term is largest about g days * 365.25/360 later.
    g = 230.0
    t0 = datetime(2026, 3, 20, 12, tzinfo=UTC)
    days = np.arange(0, 366)
    minutes = np.array([(t0 + timedelta(days=int(d))).timestamp() / 60 for d in days])
    sa = dco.sa_series(minutes, 0.1, g)
    assert abs(sa.max() - 0.1) < 1e-3 and abs(sa.min() + 0.1) < 1e-3
    assert abs(days[np.argmax(sa)] - g * 365.25 / 360) <= 3


def test_offset_keeps_the_season_out():
    rows = [{"id": f"g{k}", "lat": 53.0 + 0.1 * k, "lon": 5.0, "bias_m": -0.1, "sa_window_m": 0.08,
             "sa_amp_m": 0.1, "offset_m": -(-0.1) - 0.08 - 0.1} for k in range(4)]
    loo = dco.leave_one_out(rows)
    for x in loo:
        assert abs(x["offset_loo_m"] - (-0.08)) < 1e-9
        # in the window the level reads sa_window + sa_amp low ...
        assert abs(x["bias_window_m"] - (-0.18)) < 1e-9
        # ... and at worst right on the water over the year if the model has no season
        assert abs(x["worst_no_season_m"]) < 1e-9


def test_committed_offsets_are_consistent():
    with open(dco.DEFAULT_OUT) as f:
        doc = json.load(f)
    assert set(doc["regions"]) == set(dco.REGIONS)
    for rid, r in doc["regions"].items():
        assert len(r["gauges"]) >= vd.MIN_GAUGES
        for g in r["gauges"]:
            assert abs(g["offset_m"] - (-g["bias_m"] - g["sa_window_m"] - g["sa_amp_m"])) <= 0.0015
            assert g["sa_amp_m"] > 0 and g["km"] <= vd.MAX_KM
        assert all(x["worst_no_season_m"] <= vd.BIAS_MAX for x in r["leave_one_out"])


def test_gauge_tide_falls_back_to_the_sa_in_gauges_json():
    tide = {"vlissingen": {"constituents": {"SA": [0.0741, 215.96]}}}
    assert dco.gauge_tide({"code": "vlissingen", "sa": [9, 9]}, tide) is tide["vlissingen"]
    assert dco.gauge_tide({"code": "hoekvanholland", "sa": [0.0834, 221.44]}, tide) == {
        "constituents": {"SA": [0.0834, 221.44]}}
    with pytest.raises(KeyError):
        dco.gauge_tide({"code": "nowhere"}, tide)
