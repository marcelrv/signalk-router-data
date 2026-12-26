# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""CIOPS sea surface height archive (#54): daily means in monthly bundles."""

import json
import os
from datetime import datetime, timezone

import numpy as np
import pytest

import ciops_ssh_archive as A

LAT = np.array([45.0, 45.02, 45.04])
LON = np.array([-64.0, -63.97])


def _field(values, t, ver="CIOPSE_240_F"):
    return LAT, LON, np.array(values, dtype=np.float64), t, ver


def test_days_to_do_waits_for_the_last_run():
    now = datetime(2026, 12, 26, 2, 59, tzinfo=timezone.utc)
    assert A.days_to_do(now, 3) == ["20261222", "20261223", "20261224"]
    now = datetime(2026, 12, 26, 3, 0, tzinfo=timezone.utc)
    assert A.days_to_do(now, 1) == ["20261225"]


def test_day_mean_only_where_wet_every_hour():
    wet = [[0.1, 0.2], [0.3, 0.4], [np.nan, 0.5]]
    dries = [[0.3, 0.4], [0.5, np.nan], [np.nan, 0.7]]
    fields = [_field(wet, 0.0), None, _field(dries, 3600.0)] + [None] * (A.HOURS_PER_DAY - 3)
    cells = np.array([[0, 0], [2, 1]], dtype=np.int32)
    rec = A.day_record(fields, cells)
    assert rec["hours"] == 2
    assert rec["mean_mm"].tolist() == [[200, 300], [400, A.NODATA_MM], [A.NODATA_MM, 600]]
    assert rec["times"][:3].tolist()[0] == 0.0 and np.isnan(rec["times"][1])
    assert rec["versions"][1] == "" and rec["versions"][2] == "CIOPSE_240_F"
    assert np.allclose(rec["gauge"][0], [0.1, 0.5]) and np.isnan(rec["gauge"][1]).all()


def test_gauge_cells_take_the_nearest_wet_cell():
    wet = np.array([[False, True], [True, True], [True, True]])
    cells = A.gauge_cells(LAT, LON, wet, [{"code": "A", "lat": 45.0, "lon": -64.0},
                                         {"code": "B", "lat": 45.05, "lon": -63.96}])
    assert cells.tolist() == [[1, 0], [2, 1]]


def _rec(v, hours=24):
    return {"mean_mm": np.full((3, 2), v, dtype=np.int16), "hours": hours,
            "times": np.zeros(A.HOURS_PER_DAY), "versions": np.full(A.HOURS_PER_DAY, "V", dtype="<U32"),
            "gauge": np.zeros((A.HOURS_PER_DAY, 1), dtype=np.float32)}


def test_add_day_keeps_days_in_order_and_refuses_doubles_or_another_grid(tmp_path):
    cells = np.array([[0, 0]], dtype=np.int32)
    b = A.add_day(None, "20261203", _rec(3), LAT, LON, ["01700"], cells)
    b = A.add_day(b, "20261201", _rec(1, hours=20), LAT, LON, ["01700"], cells)
    assert b["days"].tolist() == ["20261201", "20261203"]
    assert b["mean_mm"][:, 0, 0].tolist() == [1, 3] and b["hours"].tolist() == [20, 24]
    path = str(tmp_path / A.bundle_name("east", "202612"))
    A.save_bundle(path, b)
    back = A.load_bundle(path)
    assert back["gauge_codes"].tolist() == ["01700"] and back["mean_mm"].dtype == np.int16
    with pytest.raises(ValueError, match="already"):
        A.add_day(back, "20261201", _rec(1), LAT, LON, ["01700"], cells)
    with pytest.raises(ValueError, match="grid changed"):
        A.add_day(back, "20261202", _rec(2), LAT + 0.01, LON, ["01700"], cells)


def _fake_net(monkeypatch, missing=lambda url: False, broken=lambda url: False):
    calls = []

    def fake_fetch(url, **kw):
        calls.append(url)
        if broken(url):
            raise OSError("reset")
        return None if missing(url) else url.encode()

    def fake_read(raw):
        url = raw.decode()
        if "corrupt" in url:
            raise OSError("NetCDF: HDF error")
        lead = int(url.split("_PT")[1][:3])
        day, run = url.split("/WXO-DD/")[0][-8:], url.split("Z_MSC_")[0][-2:]
        k = A.RUNS.index(run) * len(A.LEADS) + lead - 1
        t = -1.0 if "badtime" in url else A.slot_time(day, k)
        return _field([[lead / 10.0] * 2] * 3, t)

    monkeypatch.setattr(A, "fetch", fake_fetch)
    monkeypatch.setattr(A, "read_field", fake_read)
    tmp_gauges(monkeypatch)
    return calls


def tmp_gauges(monkeypatch):
    """One gauge per domain on the test grid."""
    import io
    real_open = open
    text = json.dumps({"domains": {d: [{"code": "01700", "lat": 45.0, "lon": -64.0}]
                                   for d in A.eccc_ciops.DOMAINS}})
    monkeypatch.setattr(A, "GAUGES", "<test gauges>")
    monkeypatch.setattr("builtins.open", lambda f, *a, **k: io.StringIO(text) if f == "<test gauges>"
                        else real_open(f, *a, **k))


NOW = "--now", "2026-12-02T03:00:00+00:00"  # last complete day 20261201


def test_main_fills_only_missing_days(tmp_path, monkeypatch):
    calls = _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    out = tmp_path / "bundles"
    assert A.main([str(out), "--days", "1", *NOW]) == 0
    assert len(calls) == A.HOURS_PER_DAY
    calls.clear()
    # a second run adds the day before to the loaded November bundle, a third has nothing to do
    assert A.main([str(out), "--days", "1", "--now", "2026-12-01T03:00:00+00:00"]) == 0
    assert A.main([str(out), "--days", "2", *NOW]) == 0
    assert len(calls) == A.HOURS_PER_DAY
    nov = A.load_bundle(str(out / A.bundle_name("east", "202611")))
    dec = A.load_bundle(str(out / A.bundle_name("east", "202612")))
    assert nov["days"].tolist() == ["20261130"] and dec["days"].tolist() == ["20261201"]
    assert dec["mean_mm"][0, 0, 0] == round(21 * 4 / 24 * 100)
    assert dec["gauge_cells"].shape == (1, 2) and dec["gauge_cells"].dtype == np.int32
    for b in (nov, dec):
        assert b["versions"].dtype.kind == "U" and b["hours"].dtype == np.uint8
        assert b["times"].dtype == np.float64


def test_a_partial_day_waits_until_it_is_old(tmp_path, monkeypatch):
    _fake_net(monkeypatch, missing=lambda url: "T18Z" in url and "_PT006H" in url)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    assert A.main([str(tmp_path), "--days", str(A.PARTIAL_AFTER_DAYS), *NOW]) == 0
    assert os.listdir(tmp_path) == []
    assert A.main([str(tmp_path), "--days", str(A.PARTIAL_AFTER_DAYS + 1), *NOW]) == 0
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert b["days"].tolist() == ["20261111"] and b["hours"].tolist() == [23]
    assert b["mean_mm"][0, 0, 0] == round((21 * 4 - 6) / 23 * 100)


def test_one_bad_day_does_not_stop_the_others(tmp_path, monkeypatch, capsys):
    _fake_net(monkeypatch, broken=lambda url: "/west/" in url)
    real = A.file_path
    monkeypatch.setattr(A, "file_path", lambda d, day, r, lead: real(d, day, r, lead)
                        + ("corrupt" if d == "east" and day == "20261130" else ""))
    assert A.main([str(tmp_path), "--days", "2", *NOW]) == 1
    names = sorted(capsys.readouterr().out.split())
    assert names == [A.bundle_name("east", "202612"), A.bundle_name("salish-sea", "202611"),
                     A.bundle_name("salish-sea", "202612")]


def test_no_files_fails_except_for_the_newest_day(tmp_path, monkeypatch):
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    _fake_net(monkeypatch, missing=lambda url: True)
    assert A.main([str(tmp_path), "--days", "1", *NOW]) == 0
    assert A.main([str(tmp_path), "--days", "2", *NOW]) == 1


def test_a_released_bundle_is_not_started_afresh(tmp_path, monkeypatch):
    calls = _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    names = tmp_path / "released.txt"
    names.write_text(A.bundle_name("east", "202612") + "\n")
    out = tmp_path / "bundles"
    assert A.main([str(out), "--days", "1", "--released", str(names), *NOW]) == 1
    assert calls == [] and not out.joinpath(A.bundle_name("east", "202612")).exists()


def test_main_reports_a_failed_day(tmp_path, monkeypatch):
    _fake_net(monkeypatch, broken=lambda url: True)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    assert A.main([str(tmp_path), "--days", "1", *NOW]) == 1
    assert os.listdir(tmp_path) == []


def test_read_field_from_a_netcdf_file():
    import netCDF4
    ds = netCDF4.Dataset("x.nc", "w", memory=1024, format="NETCDF4")
    ds.product_version = "CIOPSE_240_F"
    ds.createDimension("time", 1)
    ds.createDimension("latitude", 2)
    ds.createDimension("longitude", 2)
    t = ds.createVariable("time", "f8", ("time",))
    t.units = "seconds since 1950-01-01 00:00:00"
    t[:] = [(datetime(2026, 12, 1, 1, tzinfo=timezone.utc) - datetime(1950, 1, 1, tzinfo=timezone.utc)).total_seconds()]
    ds.createVariable("latitude", "f8", ("latitude",))[:] = [45.0, 45.02]
    ds.createVariable("longitude", "f8", ("longitude",))[:] = [295.0, 295.03]
    v = ds.createVariable("sossheig", "f4", ("time", "latitude", "longitude"), fill_value=1e20)
    v[0] = np.ma.masked_array([[0.5, 1e20], [-0.25, 0.0]], mask=[[0, 1], [0, 0]])
    raw = bytes(ds.close())
    lat, lon, a, tt, ver = A.read_field(raw)
    assert lon.tolist() == pytest.approx([-65.0, -64.97]) and lat.tolist() == [45.0, 45.02]
    assert np.isnan(a[0, 1]) and a[1, 0] == -0.25
    assert tt == datetime(2026, 12, 1, 1, tzinfo=timezone.utc).timestamp() and ver == "CIOPSE_240_F"


def test_gauge_cells_refuse_a_far_gauge():
    with pytest.raises(ValueError, match="deg from"):
        A.gauge_cells(LAT, LON, np.ones((3, 2), bool), [{"code": "X", "lat": 46.0, "lon": -64.0}])


def test_file_path_matches_the_datamart_names():
    assert A.file_path("west", "20261224", "18", 6) == (
        "20261224/WXO-DD/model_ciops/west/2km/18/006/"
        "20261224T18Z_MSC_CIOPS-West_SeaSfcHeight_Sfc_LatLon0.03x0.02_PT006H.nc")


def test_gauge_list_covers_every_domain():
    with open(A.GAUGES, encoding="utf-8") as f:
        domains = json.load(f)["domains"]
    assert set(domains) == set(A.eccc_ciops.DOMAINS)
    for gs in domains.values():
        codes = [g["code"] for g in gs]
        assert len(codes) == len(set(codes)) and gs
        assert all(-90 <= g["lat"] <= 90 and -180 <= g["lon"] <= 180 for g in gs)


def test_a_released_but_interrupted_bundle_counts_as_released(tmp_path, monkeypatch):
    calls = _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    names = tmp_path / "released.txt"
    names.write_text(A.bundle_name("east", "202612") + ".replaced\n")
    assert A.main([str(tmp_path / "b"), "--days", "1", "--released", str(names), *NOW]) == 1
    assert calls == []


def test_days_outside_the_window_stay_in_the_bundle(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    cells = np.array([[0, 0]], dtype=np.int32)
    b = A.add_day(None, "20261101", _rec(7), LAT, LON, ["01700"], cells)
    path = str(tmp_path / A.bundle_name("east", "202611"))
    A.save_bundle(path, b)
    assert A.main([str(tmp_path), "--days", "1", "--now", "2026-12-01T03:00:00+00:00"]) == 0
    back = A.load_bundle(path)
    assert back["days"].tolist() == ["20261101", "20261130"] and back["mean_mm"][0, 0, 0] == 7


def test_a_corrupt_bundle_fails_its_month_only(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {d: A.eccc_ciops.DOMAINS[d] for d in ("east", "west")})
    bad = tmp_path / A.bundle_name("east", "202612")
    bad.write_bytes(b"not a zip")
    assert A.main([str(tmp_path), "--days", "1", *NOW]) == 1
    assert bad.read_bytes() == b"not a zip"
    assert (tmp_path / A.bundle_name("west", "202612")).exists()


def test_a_day_without_files_fails_until_final_then_is_left_out(tmp_path, monkeypatch):
    _fake_net(monkeypatch, missing=lambda url: "/20261111/" in url or "/20261112/" in url)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    # 20261112 (19 days old) fails the run; 20261111 (20, final) is left out
    assert A.main([str(tmp_path), "--days", "21", *NOW]) == 1
    _fake_net(monkeypatch, missing=lambda url: "/20261111/" in url)
    assert A.main([str(tmp_path), "--days", "21", *NOW]) == 0
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert "20261111" not in b["days"].tolist() and "20261112" in b["days"].tolist()


def test_a_file_on_another_grid_is_left_out_once_final(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    fake = A.read_field

    def read(raw):
        lat, lon, a, t, v = fake(raw)
        return (lat + 1.0, lon, a, t, v) if "T12Z" in raw.decode() and "_PT003H" in raw.decode() else (lat, lon, a, t, v)

    monkeypatch.setattr(A, "read_field", read)
    assert A.main([str(tmp_path), "--days", "21", *NOW]) == 1  # the young days fail
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert b["days"].tolist() == ["20261111"] and b["hours"].tolist() == [23]
    assert np.isnan(b["times"][0, 14]) and b["lat"].tolist() == LAT.tolist()


def test_a_bad_file_is_left_out_once_the_day_is_final(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    real = A.file_path
    monkeypatch.setattr(A, "file_path", lambda d, day, r, lead: real(d, day, r, lead)
                        + ("corrupt" if r == "06" and lead == 2 else ""))
    # young days fail, the final one (20 days old) is stored without the bad hour
    assert A.main([str(tmp_path), "--days", "21", *NOW]) == 1
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert b["days"].tolist() == ["20261111"] and b["hours"].tolist() == [23]
    assert np.isnan(b["times"][0, 7])


def test_later_days_keep_the_month_s_gauge_cells(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    cells = np.array([[2, 1]], dtype=np.int32)
    A.save_bundle(str(tmp_path / A.bundle_name("east", "202611")),
                  A.add_day(None, "20261101", _rec(7), LAT, LON, ["99999"], cells))
    assert A.main([str(tmp_path), "--days", "2", *NOW]) == 0
    nov = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    dec = A.load_bundle(str(tmp_path / A.bundle_name("east", "202612")))
    assert nov["gauge_codes"].tolist() == ["99999"] and nov["gauge_cells"].tolist() == [[2, 1]]
    assert dec["gauge_codes"].tolist() == ["01700"] and dec["gauge_cells"].tolist() == [[0, 0]]


def test_an_uploading_name_counts_as_released(tmp_path, monkeypatch):
    calls = _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    names = tmp_path / "released.txt"
    names.write_text(A.bundle_name("east", "202612") + ".uploading\n")
    assert A.main([str(tmp_path / "b"), "--days", "1", "--released", str(names), *NOW]) == 1
    assert calls == []


def test_fetch_404_is_none_and_errors_are_retried(monkeypatch):
    import io
    import urllib.error
    tries = []

    def opener(req, timeout):
        tries.append(req.full_url)
        if "missing" in req.full_url:
            raise urllib.error.HTTPError(req.full_url, 404, "Not Found", None, None)
        if len(tries) < 3:
            raise urllib.error.HTTPError(req.full_url, 503, "Busy", None, None)
        return io.BytesIO(b"ok")

    monkeypatch.setattr(A.urllib.request, "urlopen", opener)
    monkeypatch.setattr(A.time, "sleep", lambda s: None)
    assert A.fetch("https://x/missing") is None and len(tries) == 1
    tries.clear()
    assert A.fetch("https://x/f") == b"ok" and len(tries) == 3
    tries.clear()
    monkeypatch.setattr(A.urllib.request, "urlopen",
                        lambda req, timeout: (_ for _ in ()).throw(OSError("reset")))
    with pytest.raises(OSError):
        A.fetch("https://x/f")


def test_a_field_at_the_wrong_time_fails_the_day(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    real = A.file_path
    monkeypatch.setattr(A, "file_path", lambda d, day, r, lead: real(d, day, r, lead) + "badtime")
    assert A.main([str(tmp_path), "--days", "1", *NOW]) == 1
    assert os.listdir(tmp_path) == []


def test_slot_times():
    t0 = datetime(2026, 12, 1, tzinfo=timezone.utc).timestamp()
    assert A.slot_time("20261201", 0) == t0 + 3600
    assert A.slot_time("20261201", A.HOURS_PER_DAY - 1) == t0 + 24 * 3600


def test_fields_of_different_shapes_fail():
    with pytest.raises(ValueError, match="shapes"):
        A.wet_every_hour([_field([[0.1, 0.2]] * 3, 0.0), _field([[0.1]] * 3, 0.0)])


def test_deadline_stops_new_days(tmp_path, monkeypatch):
    calls = _fake_net(monkeypatch)
    assert A.main([str(tmp_path), "--days", "3", "--deadline-minutes", "0", *NOW]) == 1
    assert calls == [] and os.listdir(tmp_path) == []


def test_since_skips_earlier_days(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    assert A.main([str(tmp_path), "--days", "5", "--since", "20261130", *NOW]) == 0
    assert A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))["days"].tolist() == ["20261130"]


def test_now_with_an_offset_counts_in_utc(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    # 04:00+01:00 is 03:00Z: 20261201 is complete
    assert A.main([str(tmp_path), "--days", "1", "--now", "2026-12-02T04:00:00+01:00"]) == 0
    assert A.load_bundle(str(tmp_path / A.bundle_name("east", "202612")))["days"].tolist() == ["20261201"]


def test_a_month_started_with_since_keeps_skipping_earlier_days(tmp_path, monkeypatch):
    calls = _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    assert A.main([str(tmp_path), "--days", "5", "--since", "20261130", "--now", "2026-12-01T03:00:00+00:00"]) == 0
    calls.clear()
    assert A.main([str(tmp_path), "--days", "5", "--now", "2026-12-01T03:00:00+00:00"]) == 0
    assert calls == []
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert b["days"].tolist() == ["20261130"] and str(b["since"]) == "20261130"


def test_a_failed_download_is_left_out_once_final(tmp_path, monkeypatch):
    _fake_net(monkeypatch, broken=lambda url: "T00Z" in url and "_PT001H" in url)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    assert A.main([str(tmp_path), "--days", "21", *NOW]) == 1  # the young days fail
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert b["days"].tolist() == ["20261111"] and b["hours"].tolist() == [23]


def test_a_download_error_waits_for_the_day_s_last_run(tmp_path, monkeypatch):
    _fake_net(monkeypatch, broken=lambda url: "/20261111/" in url and "T00Z" in url and "_PT001H" in url)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    # 20261111 is final (20 days old) but not the window's last day: it fails and is not stored
    assert A.main([str(tmp_path), "--days", "25", *NOW]) == 1
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert "20261111" not in b["days"].tolist() and "20261112" in b["days"].tolist()


def test_a_download_error_on_a_young_last_day_fails(tmp_path, monkeypatch):
    # --days 1: the newest day is the window's last but not final, so an error fails the run
    _fake_net(monkeypatch, broken=lambda url: "/20261201/" in url and "T00Z" in url and "_PT001H" in url)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    assert A.main([str(tmp_path), "--days", "1", *NOW]) == 1
    assert not (tmp_path / A.bundle_name("east", "202612")).exists()


def test_a_last_day_with_only_download_errors_fails(tmp_path, monkeypatch):
    _fake_net(monkeypatch, broken=lambda url: "/20261111/" in url)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    assert A.main([str(tmp_path), "--days", "21", *NOW]) == 1
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert "20261111" not in b["days"].tolist()


def test_a_field_beyond_the_int16_range_is_left_out_once_final(tmp_path, monkeypatch):
    _fake_net(monkeypatch)
    monkeypatch.setattr(A.eccc_ciops, "DOMAINS", {"east": A.eccc_ciops.DOMAINS["east"]})
    fake = A.read_field

    def read(raw):
        lat, lon, a, t, v = fake(raw)
        return (lat, lon, a + 40.0, t, v) if "T06Z" in raw.decode() and "_PT001H" in raw.decode() else (lat, lon, a, t, v)

    monkeypatch.setattr(A, "read_field", read)
    assert A.main([str(tmp_path), "--days", "21", *NOW]) == 1  # the young days fail
    b = A.load_bundle(str(tmp_path / A.bundle_name("east", "202611")))
    assert b["days"].tolist() == ["20261111"] and b["hours"].tolist() == [23]
