# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""Gauge check of the NOAA OFS chart-datum water level (#55): file schedule,
pooling, model version, cell choice, the CO-OPS reader and the gauge list.
Offline."""

import json
import os
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest

import gauge_obs
import validate_datum as vd
import validate_ofs as vo

HERE = os.path.dirname(os.path.abspath(__file__))
GAUGES = os.path.join(HERE, "..", "gauges.json")
UTC = timezone.utc


def _m(cycles, step, first):
    return {"cycles": cycles, "forecast_step_hours": step, "first_forecast_hour": first}


# ---------------------------------------------------------------------------
# schedule
# ---------------------------------------------------------------------------

def test_schedule_hourly_six_hourly_cycles_covers_every_hour_once():
    start, end = datetime(2026, 12, 1, tzinfo=UTC), datetime(2026, 12, 3, tzinfo=UTC)
    files = vo.schedule(_m(["00", "06", "12", "18"], 1, 1), start, end)
    times = [f[3] for f in files]
    assert len(times) == 48 and times == sorted(set(times))
    assert times[0] == start.timestamp() and times[-1] == end.timestamp() - 3600
    assert {f[2] for f in files} == {1, 2, 3, 4, 5, 6}
    # 00Z on the 1st comes from the 18Z cycle of the day before, lead +6.
    day, cyc, lead, _ = files[0]
    assert (day.day, cyc, lead) == (30, "18", 6)


def test_schedule_first_hour_zero_starts_at_one_step():
    files = vo.schedule(_m(["00", "06", "12", "18"], 1, 0),
                        datetime(2026, 12, 1, tzinfo=UTC), datetime(2026, 12, 2, tzinfo=UTC))
    assert {f[2] for f in files} == {1, 2, 3, 4, 5, 6} and len(files) == 24


def test_schedule_three_hourly_and_one_cycle_a_day():
    start, end = datetime(2026, 12, 1, tzinfo=UTC), datetime(2026, 12, 2, tzinfo=UTC)
    three = vo.schedule(_m(["03", "09", "15", "21"], 3, 3), start, end)
    assert [f[3] - start.timestamp() for f in three] == [h * 3600 for h in range(0, 24, 3)]
    assert {f[2] for f in three} == {3, 6}
    daily = vo.schedule(_m(["03"], 3, 3), start, end)
    assert len(daily) == 8 and {f[2] for f in daily} <= set(range(3, 25, 3))


def test_file_url():
    url = vo.file_url("tbofs", datetime(2026, 12, 23, tzinfo=UTC), "00", 1)
    assert url == ("https://noaa-nos-ofs-pds.s3.amazonaws.com/tbofs/netcdf/2026/12/23/"
                   "tbofs.t00z.20261223.regulargrid.f001.nc")


def test_field_for():
    assert vo.field_for("cbofs") == ("zetatomllw", "mllw", "MLLW")
    assert vo.field_for("lsofs") == ("zeta", "lwd", "LWD")


# ---------------------------------------------------------------------------
# model version
# ---------------------------------------------------------------------------

def test_model_version_roms_package():
    attrs = {"code_dir": b"/lfs/h1/ops/para/packages/nosofs.v3.6.18/sorc/ROMS.fd", "source": b"x"}
    assert vo.model_version(attrs) == "nosofs.v3.6.18"


def test_model_version_fvcom_source_and_none():
    assert vo.model_version({"source": b"FVCOM_4.4.7"}) == "FVCOM_4.4.7"
    assert vo.model_version({}) is None


# ---------------------------------------------------------------------------
# pooling as the generator does it
# ---------------------------------------------------------------------------

def test_block_means_matches_generator_pooling():
    gofs = pytest.importorskip("generate_ofs_gribs")
    rng = np.random.default_rng(1)
    ny, nx, ps = 6, 9, 3
    z = rng.normal(0, 0.5, (ny, nx))
    fld = z + 0.4
    u = rng.normal(0, 1, (ny, nx))
    v = rng.normal(0, 1, (ny, nx))
    u[0, 0] = np.nan                   # dry: no currents
    z[1, 1] = 9.97e36                  # fill value
    depth = np.full((ny, nx), 5.0)
    depth[2, 2] = -0.4                 # nearly dry: zeta + h <= 0.3 m
    mask = np.ones((ny, nx), bool)
    mask[5, 8] = False
    got = vo.block_means(fld, z, u, v, mask, depth, ps, gofs.WL_MIN_DEPTH_M)
    zc = np.where(np.abs(z) < 1e3, z, np.nan)
    wet = mask & np.isfinite(u) & np.isfinite(v) & np.isfinite(zc) & (zc + depth > gofs.WL_MIN_DEPTH_M)
    want, _ = gofs._pool_weighted(np.where(wet, fld, 0.0), wet, ps)
    np.testing.assert_allclose(got, want)


def test_block_means_all_dry_block_is_nan_and_no_depth_skips_test():
    ps = 2
    z = np.zeros((2, 4))
    u = np.ones((2, 4))
    u[:, :2] = np.nan
    got = vo.block_means(z + 1, z, u, u, np.ones((2, 4), bool), None, ps, 0.3)
    assert np.isnan(got[0, 0]) and got[0, 1] == 1.0


# ---------------------------------------------------------------------------
# cell choice
# ---------------------------------------------------------------------------

class _Grid:
    lat_p = np.array([[40.0, 40.0], [40.1, 40.1]])
    lon_p = np.array([[-70.0, -69.9], [-70.0, -69.9]])


def test_pick_cell_nearest_with_enough_values():
    v = np.ones((10, 2))
    v[:5, 0] = np.nan                  # nearest cell: half the steps only
    s = {"t": np.arange(10.0), "v": v, "cells": [(0, 0, 0.5), (1, 1, 1.5)]}
    got = vo.pick_cell(s, _Grid)
    assert got["km"] == 1.5 and (got["lat"], got["lon"]) == (40.1, -69.9)
    s["v"][:, 1] = np.nan
    assert vo.pick_cell(s, _Grid) is None


# ---------------------------------------------------------------------------
# CO-OPS reader
# ---------------------------------------------------------------------------

def test_parse_coops_drops_flagged_and_empty_and_sorts():
    payload = {"data": [
        {"t": "2026-12-01 00:06", "v": "0.512", "f": "0,0,0,0", "q": "p"},
        {"t": "2026-12-01 00:00", "v": "0.500", "f": "1,0,0,0", "q": "p"},   # O only: kept
        {"t": "2026-12-01 00:12", "v": "", "f": "0,0,0,0", "q": "p"},
        {"t": "2026-12-01 00:18", "v": "0.9", "f": "0,1,0,0", "q": "p"},     # flat
        {"t": "2026-12-01 00:24", "v": "0.9", "f": "0,0,1,0", "q": "p"},     # rate
        {"t": "2026-12-01 00:30", "v": "0.9", "f": "0,0,0,1", "q": "p"},     # limit
        {"t": "2026-12-01 00:36", "v": "0.530", "q": "v"},
    ]}
    t, v = gauge_obs.parse_coops(payload)
    t0 = datetime(2026, 12, 1, tzinfo=UTC).timestamp()
    assert list(t - t0) == [0, 360, 2160]
    np.testing.assert_allclose(v, [0.5, 0.512, 0.53])


def test_parse_coops_error_answer_is_no_data():
    t, v = gauge_obs.parse_coops({"error": {"message": "No data was found."}})
    assert t.size == 0 and v.size == 0
    with pytest.raises(ValueError):
        gauge_obs.parse_coops(None)
    with pytest.raises(ValueError, match="Range Limit"):
        gauge_obs.parse_coops({"error": "Range Limit Exceeded"})


def test_coops_requests_in_chunks_on_the_gauge_datum(monkeypatch):
    seen = []

    def fake_get(url, timeout=120):
        seen.append(url)
        return json.dumps({"data": []}).encode()

    monkeypatch.setattr(gauge_obs, "_get", fake_get)
    g = {"station": "8726607", "datum": "MLLW"}
    t, v, datums = gauge_obs.coops(g, datetime(2026, 11, 1, tzinfo=UTC), datetime(2026, 12, 15, tzinfo=UTC))
    assert len(seen) == 2 and all("datum=MLLW" in u and "station=8726607" in u for u in seen)
    assert all("application=" in u for u in seen)
    assert datums == {"MLLW"} and t.size == 0


# ---------------------------------------------------------------------------
# gate and gauge list
# ---------------------------------------------------------------------------

def test_score_with_fixed_lower_bound():
    t = np.arange(0, 30 * 24) * 3600.0
    obs = 0.5 + 0.4 * np.cos(2 * np.pi * t / (12.42 * 3600))
    low = vd.score(t, obs - 0.30, t, obs, t.size, "zetatomllw", None, min_bias=-vd.OFFICIAL_MIN_M)
    assert low["verdict"] == "pass" and low["min_bias_m"] == -0.35 and "sep_surface_m" not in low
    high = vd.score(t, obs + 0.12, t, obs, t.size, "zetatomllw", None, min_bias=-vd.OFFICIAL_MIN_M)
    assert high["verdict"] == "fail" and "too much water" in high["reasons"][0]


def test_ofs_gauges_listed_for_every_region():
    gofs = pytest.importorskip("generate_ofs_gribs")
    with open(GAUGES) as f:
        regions = json.load(f)["regions"]
    for mid in ("sfbofs", "cbofs", "dbofs", "tbofs", "gomofs", "ciofs", "ngofs2", "sscofs", "wcofs",
                "leofs", "lmhofs", "loofs", "lsofs"):
        assert mid in gofs.MODELS and len(regions[mid]) >= 3, mid
        want = "LWD" if mid in vo.GREAT_LAKES else "MLLW"
        for g in regions[mid]:
            assert g["source"] == "coops" and g["datum"] == want and g["station"] == g["id"], (mid, g)


# ---------------------------------------------------------------------------
# review follow-ups
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("mid", ["sfbofs", "cbofs", "dbofs", "tbofs", "gomofs", "ciofs", "ngofs2",
                                 "sscofs", "wcofs", "leofs", "lmhofs", "loofs", "lsofs"])
def test_schedule_of_every_model_covers_each_step_once(mid):
    gofs = pytest.importorskip("generate_ofs_gribs")
    m = gofs.MODELS[mid]
    start, end = datetime(2026, 12, 1, tzinfo=UTC), datetime(2026, 12, 4, tzinfo=UTC)
    files = vo.schedule(m, start, end)
    step = vo.sample_step_h(m) * 3600
    times = [f[3] for f in files]
    assert times == list(np.arange(start.timestamp(), end.timestamp(), step))
    first = max(int(m.get("first_forecast_hour", 0)), int(m["forecast_step_hours"]))
    assert all(f[2] >= first and f[1] in m["cycles"] for f in files)


def test_block_means_nan_depth_is_dry_and_deep_water_is_wet():
    z = np.zeros((2, 2))
    u = np.ones((2, 2))
    depth = np.array([[np.nan, 4000.0], [np.nan, np.nan]])
    got = vo.block_means(z + 1.0, z, u, u, np.ones((2, 2), bool), depth, 2, 0.3)
    assert got[0, 0] == 1.0          # only the 4000 m cell is wet
    all_nan = vo.block_means(z + 1.0, z, u, u, np.ones((2, 2), bool), np.full((2, 2), np.nan), 2, 0.3)
    assert np.isnan(all_nan[0, 0])


def test_window_pooling_matches_full_grid_pooling():
    """candidates() windows start on block edges away from the origin: the
    pooled cell read from the window equals the cell of the full grid."""
    rng = np.random.default_rng(7)
    ny, nx, ps = 40, 50, 4
    lat = np.repeat(30 + 0.01 * np.arange(ny)[:, None], nx, axis=1)
    lon = np.repeat(-80 + 0.01 * np.arange(nx)[None, :], ny, axis=0)
    z = rng.normal(0, 0.3, (ny, nx))
    fld, u, mask, depth = z + 0.5, rng.normal(0, 1, (ny, nx)), rng.random((ny, nx)) > 0.2, np.full((ny, nx), 10.0)
    grid = vo.OfsGrid.__new__(vo.OfsGrid)
    grid.ps = ps
    grid.lat_p = lat[:ny // ps * ps, :nx // ps * ps].reshape(ny // ps, ps, nx // ps, ps).mean(axis=(1, 3))
    grid.lon_p = lon[:ny // ps * ps, :nx // ps * ps].reshape(ny // ps, ps, nx // ps, ps).mean(axis=(1, 3))
    full = vo.block_means(fld, z, u, u, mask, depth, ps, 0.3)
    c = grid.candidates({"lat": 30.25, "lon": -79.7})
    j0, j1, i0, i1 = c["window"]
    assert j0 > 0 and i0 > 0 and j0 % ps == 0 and i0 % ps == 0
    part = vo.block_means(fld[j0:j1, i0:i1], z[j0:j1, i0:i1], u[j0:j1, i0:i1], u[j0:j1, i0:i1],
                          mask[j0:j1, i0:i1], depth[j0:j1, i0:i1], ps, 0.3)
    b0j, b0i = c["block0"]
    for j, i, _ in c["cells"]:
        np.testing.assert_equal(part[j - b0j, i - b0i], full[j, i])


def test_offset_fingerprint_same_and_changed():
    rng = np.random.default_rng(3)
    ny, nx = 64, 96
    zeta = rng.normal(0, 0.5, (ny, nx))
    off = 0.5 + 0.01 * np.arange(nx)[None, :] + np.zeros((ny, 1))
    mask = np.ones((ny, nx), bool)
    depth = np.full((ny, nx), 30.0)
    depth[:, :10] = 2.0                                            # shallow: may fall dry
    a = vo.offset_fingerprint(zeta + off, zeta, mask, depth)
    a["grid_sha256"] = "g"
    assert a["cells"] == ny * (nx - 10) and len(a["tiles"]) == vo.FINGERPRINT_TILES
    # Other time: other zeta, ~1e-7 m noise, and shallow cells dry (fill) in one file.
    z2 = zeta * 2
    f2 = z2 + off + 1e-7
    z2[:, :10] = -99999.0
    b = {**vo.offset_fingerprint(f2, z2, mask, depth), "grid_sha256": "g"}
    assert vo.same_offset(a, b)
    off2 = off.copy()
    off2[41, 61] += 0.15                                           # one cell: moves its tile's max
    c = {**vo.offset_fingerprint(zeta + off2, zeta, mask, depth), "grid_sha256": "g"}
    assert not vo.same_offset(a, c)
    assert not vo.same_offset(a, {**a, "grid_sha256": "h"})
    assert not vo.same_offset(a, None)
    gl = vo.offset_fingerprint(zeta, zeta, mask, None)             # Great Lakes: zeta itself
    assert gl["min_m"] == gl["max_m"] == 0.0 and gl["cells"] == ny * nx


def test_parse_coops_raises_on_other_errors():
    with pytest.raises(ValueError, match="no MLLW"):
        gauge_obs.parse_coops({"error": {"message": "There is no MLLW for the station: 9063053"}})


def test_coops_chunks_stay_within_the_api_limit(monkeypatch):
    seen = []
    monkeypatch.setattr(gauge_obs, "_get", lambda url, timeout=120: seen.append(url) or b'{"data": []}')
    gauge_obs.coops({"station": "1", "datum": "LWD"}, datetime(2026, 9, 1, tzinfo=UTC),
                    datetime(2026, 12, 1, tzinfo=UTC))
    from urllib.parse import parse_qs, urlparse
    spans = []
    for u in seen:
        q = parse_qs(urlparse(u).query)
        a = datetime.strptime(q["begin_date"][0], "%Y%m%d %H:%M")
        b = datetime.strptime(q["end_date"][0], "%Y%m%d %H:%M")
        spans.append((a, b))
        assert (b - a).days <= 31
    assert spans[0][0] == datetime(2026, 9, 1) and spans[-1][1] == datetime(2026, 12, 1)
    assert all(spans[k][1] == spans[k + 1][0] for k in range(len(spans) - 1))


def test_used_ofs_gauges_lie_in_their_model_bounds():
    gofs = pytest.importorskip("generate_ofs_gribs")
    with open(GAUGES) as f:
        regions = json.load(f)["regions"]
    for mid, m in gofs.MODELS.items():
        for g in regions.get(mid, []):
            b = m["bounds"]
            assert b["min_lat"] <= g["lat"] <= b["max_lat"] and b["min_lon"] <= g["lon"] <= b["max_lon"], (mid, g["id"])


T = [0.5, 0.4, 0.6]
FP = {"cells": 2, "tiles": [[T, None], [T, T]], "min_m": 0.4, "max_m": 0.6, "grid_sha256": "a"}


@pytest.mark.parametrize("versions, changed, last, want", [
    ({"nosofs.v3.6.18": 720}, 0, FP, ("pass", "ok")),
    ({"nosofs.v3.6.18": 300, "nosofs.v3.7.0": 420}, 0, FP, ("mixed versions", "mixed versions")),
    ({"FVCOM_4.4.7": 720}, 3, FP, ("mixed versions", "mixed versions")),
    ({"FVCOM_4.4.7": 720}, 0, {**FP, "grid_sha256": "b"}, ("mixed versions", "mixed versions")),
    ({"FVCOM_4.4.7": 720}, 0, {**FP, "tiles": [[T, None], [T, [0.5, 0.4, 0.61]]]}, ("mixed versions", "mixed versions")),
    ({"FVCOM_4.4.7": 720}, 0, {**FP, "tiles": [[T, T], [T, T]]}, ("mixed versions", "mixed versions")),
    ({"FVCOM_4.4.7": 720}, 0, {**FP, "max_m": 0.7}, ("mixed versions", "mixed versions")),
    ({None: 720}, 0, FP, ("unknown model version", "unknown model version")),
    ({"FVCOM_4.4.7": 720}, 0, None, ("offset not verified", "offset not verified")),
])
def test_binding_verdict_only_ok_keeps_the_gauge_verdict(versions, changed, last, want):
    assert vo.binding_verdict("pass", versions, changed, FP, last) == want
    region, _ = vo.binding_verdict("pass", versions, changed, FP, last)
    assert region == "pass" or "pass" not in region
    assert vo.binding_verdict("fail", versions, changed, FP, last)[0] == "fail"


def test_coops_caches_only_final_answers(monkeypatch, tmp_path):
    calls = []
    q = {"q": "v"}
    monkeypatch.setattr(gauge_obs, "_get", lambda url, timeout=120: calls.append(url) or json.dumps(
        {"data": [{"t": "2026-01-01 00:00", "v": "0.1", "f": "0,0,0,0", **q}]}).encode())
    g = {"station": "1", "datum": "MLLW"}
    old = (datetime(2026, 1, 1, tzinfo=UTC), datetime(2026, 1, 2, tzinfo=UTC))
    gauge_obs.coops(g, *old, cache_dir=str(tmp_path))
    gauge_obs.coops(g, *old, cache_dir=str(tmp_path))
    assert len(calls) == 1                         # old chunk: cached
    now = datetime.now(UTC).replace(minute=0, second=0, microsecond=0)
    recent = (now - timedelta(days=2), now - timedelta(days=1))
    gauge_obs.coops(g, *recent, cache_dir=str(tmp_path))
    gauge_obs.coops(g, *recent, cache_dir=str(tmp_path))
    assert len(calls) == 3                         # recent chunk: not cached
    q["q"] = "p"
    late = (datetime(2026, 2, 1, tzinfo=UTC), datetime(2026, 2, 2, tzinfo=UTC))
    gauge_obs.coops(g, *late, cache_dir=str(tmp_path))
    gauge_obs.coops(g, *late, cache_dir=str(tmp_path))
    assert len(calls) == 5                         # old but preliminary: not cached


def test_same_offset_field_compares_cells_defined_in_both():
    a = np.array([[0.5, 0.6], [np.nan, 0.7]], dtype=np.float32)
    b = np.array([[0.5 + 1e-7, np.nan], [0.9, 0.7]], dtype=np.float32)
    assert vo.same_offset_field(a, b)
    b[0, 0] = 0.51
    assert not vo.same_offset_field(a, b)
    assert not vo.same_offset_field(a, None) and not vo.same_offset_field(a, a[:1])


def test_dump_report_round_trips_with_compact_tiles():
    fp = {"cells": 3, "tiles": [[[0.5, 0.4, 0.6], None], [None, [1.0, 1.0, 1.0]]], "grid_sha256": "g"}
    rep = {"start": "s", "end": "e", "regions": {"cbofs": {"verdict": "pass", "datum_offset": fp},
                                                 "loofs": {"verdict": "no data", "datum_offset": None}}}
    text = vo.dump_report(rep)
    assert json.loads(text) == rep
    assert '[[0.5,0.4,0.6],null]' in text


def test_binding_verdict_short_window_does_not_pass():
    region, binding = vo.binding_verdict("pass", {"FVCOM_4.4.7": 48}, 0, FP, FP, days=2)
    assert "pass" not in region and binding.startswith("window shorter")


def test_mllw_is_chart_datum_for_coops_gauges_only():
    assert "mllw" not in gauge_obs.CHART_DATUM_NAMES and "mllw" in gauge_obs.COOPS_CHART_DATUMS


def test_offsets_changed_takes_a_late_reference_for_cells_dry_at_first():
    ref = [np.array([[0.5, np.nan]])]
    assert not vo.offsets_changed(ref, [np.array([[0.5, 0.5]])])     # cell wets: reference 0.5
    assert not vo.offsets_changed(ref, [np.array([[0.5, np.nan]])])  # dry again: kept
    assert vo.offsets_changed(ref, [np.array([[0.5, 0.7]])])         # wet with another offset
    assert vo.offsets_changed([np.array([[0.5]])], [np.array([[0.51]])])


def test_same_grid_compares_the_window_bit_for_bit():
    g = vo.OfsGrid.__new__(vo.OfsGrid)
    lat = np.arange(12.0).reshape(3, 4)
    h = np.full((3, 4), 5.0)
    h[0, 0] = np.nan
    g.raw = {"Latitude": lat, "Longitude": lat + 100, "h": h}
    w = (0, 2, 0, 2)
    geo = (lat[:2, :2].copy(), lat[:2, :2] + 100, h[:2, :2].copy())
    assert g.same_grid(w, geo)
    geo[2][1, 1] = 6.0                                               # other bathymetry
    assert not g.same_grid(w, geo)
    assert not g.same_grid(w, (lat[:2, :2], lat[:2, :2] + 100, None))


def test_coops_http_400_raises_with_the_co_ops_reason(monkeypatch):
    import io
    import urllib.error

    def bad(url, timeout=120):
        raise urllib.error.HTTPError(url, 400, "Bad Request", {}, io.BytesIO(
            b'{"error": {"message":" The supported Datum values are: MSL, NAVD"}}'))

    monkeypatch.setattr(gauge_obs, "_get", bad)
    with pytest.raises(ValueError, match="supported Datum values are: MSL, NAVD.*HTTP 400"):
        gauge_obs.coops({"station": "8777812", "datum": "MLLW"}, datetime(2026, 11, 24, tzinfo=UTC),
                        datetime(2026, 11, 25, tzinfo=UTC))


# ---------------------------------------------------------------------------
# PR review follow-ups
# ---------------------------------------------------------------------------

def _fake_grid(ny=4, nx=4, ps=2):
    g = vo.OfsGrid.__new__(vo.OfsGrid)
    g.ps, g.min_depth, g.depth = ps, 0.3, None
    lat = np.repeat(40 + 0.01 * np.arange(ny)[:, None], nx, axis=1)
    lon = np.repeat(-70 + 0.01 * np.arange(nx)[None, :], ny, axis=0)
    g.lat_p = lat.reshape(ny // ps, ps, nx // ps, ps).mean(axis=(1, 3))
    g.lon_p = lon.reshape(ny // ps, ps, nx // ps, ps).mean(axis=(1, 3))
    g.raw = {"Latitude": lat, "Longitude": lon, "h": np.full((ny, nx), 10.0)}
    g.offset = np.full((ny, nx), 0.5, dtype=np.float32)
    return g


def _arrays(g, w, off=0.5, mask=None):
    j0, j1, i0, i1 = w
    z = np.zeros((j1 - j0, i1 - i0))
    u = np.ones_like(z)
    m = np.ones_like(z) if mask is None else mask
    geo = tuple(g.raw[n][j0:j1, i0:i1] for n in vo.GRID_VARS)
    return (z + off, z, u, u, m, geo)


def test_candidates_include_every_cell_within_the_radius():
    g = vo.OfsGrid.__new__(vo.OfsGrid)
    g.ps = 1
    g.lat_p, g.lon_p = np.meshgrid(38 + 0.01 * np.arange(10), -122 + 0.01 * np.arange(10), indexing="ij")
    c = g.candidates({"lat": 38.045, "lon": -121.955, "max_km": 3})
    d = vd.km(38.045, -121.955, g.lat_p, g.lon_p)
    assert len(c["cells"]) == int((d <= g.radius({"lat": 38.045, "max_km": 3})).sum()) > 9
    assert [x[2] for x in c["cells"]] == sorted(x[2] for x in c["cells"])


def test_region_series_missing_steps_offset_reference_and_cycle_mask(monkeypatch):
    g = _fake_grid()
    gauge = {"id": "1", "lat": 40.005, "lon": -69.995}
    w = g.candidates(gauge)["window"]
    day = datetime(2026, 12, 1, tzinfo=UTC)
    files = [(day, "00", k, day.timestamp() + k * 3600) for k in (1, 2, 3, 4)]
    dry = np.zeros((w[1] - w[0], w[3] - w[2]))
    results = [([_arrays(g, w, mask=dry)], "v1"),        # cycle's first file: all masked
               None,                                    # missing file
               ([_arrays(g, w)], "v1"),                 # wet mask, but the cycle mask is kept
               ([_arrays(g, w, off=0.6)], "v1")]        # NOAA's offset changed
    monkeypatch.setattr(vo, "_read_all", lambda f, j, n: zip(f, results))
    series, versions, counts = vo.region_series("tbofs", g, [gauge], files, 1)
    v = series["1"]["v"][:, 0]
    assert series["1"]["t"].size == 4 and np.isnan(v).all()   # masked or missing at every step
    assert counts["missing"] == 1 and counts["offset_changed"] == 1 and versions == {"v1": 3}


def test_region_series_checks_offset_against_the_bound_first_file(monkeypatch):
    g = _fake_grid()
    gauge = {"id": "1", "lat": 40.005, "lon": -69.995}
    w = g.candidates(gauge)["window"]
    day = datetime(2026, 12, 1, tzinfo=UTC)
    files = [(day, "00", 1, day.timestamp())]
    monkeypatch.setattr(vo, "_read_all", lambda f, j, n: zip(f, [([_arrays(g, w, off=0.7)], "v1")]))
    _, _, counts = vo.region_series("tbofs", g, [gauge], files, 1)
    assert counts["offset_changed"] == 1                       # first window read differs from grid.offset


def test_discover_gauges_keeps_regions_it_does_not_draft(monkeypatch, tmp_path):
    import discover_gauges
    import datum_separation
    out = tmp_path / "gauges.json"
    ofs = {"cbofs": [{"id": "8636580", "source": "coops", "use": True}]}
    out.write_text(json.dumps({"comment": "x", "regions": ofs}))
    monkeypatch.setattr(datum_separation, "load", lambda *a, **k: {"grids": []})
    monkeypatch.setattr("sys.argv", ["discover_gauges.py", "--out", str(out), "--month", "202611"])
    discover_gauges.main()
    assert json.loads(out.read_text())["regions"] == ofs


def test_cell_offset_and_accept_low_reason():
    class G:
        ps = 2
        offset = np.array([[1.0, 1.2, np.nan, 5.0], [1.1, 1.1, np.nan, np.nan]])
        mask = np.array([[1, 1, 1, 0], [1, 0, 1, 1]])
    assert vo.cell_offset(G, (0, 0)) == pytest.approx((1.1, 1.0, 1.2))   # the unmasked 1.1 is left out
    assert vo.cell_offset(G, (0, 1)) is None                             # 5.0 is masked
    g = {"accept_low": "sourced", "accept_low_offset_m": 1.732}
    assert vo.accept_low_reason(g, (1.732, 1.727, 1.736)) == ("sourced", None)
    reason, note = vo.accept_low_reason(g, (1.70, 1.69, 1.71))
    assert reason is None and "1.690..1.710 m" in note and "1.732 m" in note
    # The mean matches but scored cells may sit at either end: refused.
    assert vo.accept_low_reason(g, (1.732, 1.700, 1.764))[0] is None
    assert vo.accept_low_reason(g, None)[0] is None
    assert vo.accept_low_reason({"accept_low": "sourced"}, None) == ("sourced", None)
    assert vo.accept_low_reason({}, 1.0) == (None, None)
    for bad in (float("nan"), None, "1.732", True, 10 ** 400):     # present but not a number: withheld
        reason, note = vo.accept_low_reason({**g, "accept_low_offset_m": bad}, (1.73, 1.73, 1.73))
        assert reason is None and "is not a number" in note
    assert vo.accept_low_reason(g, (1.732, 1.722, 1.742)) == ("sourced", None)   # exactly the tolerance
    assert vo.accept_low_reason(g, (1.732, 1.732, 1.7422))[0] is None             # 10.2 mm: not rounded away
    f32 = float(np.float32(np.float32(0.71) - np.float32(-1.0)))                   # 1.71 as float32
    assert vo.accept_low_reason({**g, "accept_low_offset_m": 1.7}, (f32, f32, f32))[0] == "sourced"
    assert vo.accept_low_reason(g, (None, 1.73, 1.735)) == ("sourced", None)      # no first-file mean
    assert vo.accept_low_reason(g, (1.732, float("nan"), 1.732))[0] is None        # a NaN bound fails


def test_validate_region_ties_accept_low_to_the_cell_offset(monkeypatch):
    t = np.arange(0, 30 * 86400, 3600.0)
    obs = np.sin(t / 44712.0 * 2 * np.pi)

    class Grid:
        ps, version, fingerprint = 1, "v1", {"tiles": []}
        offset = np.array([[1.732, 1.9, 1.732]])
        mask = np.array([[1, 1, 0]])       # D's cell is dry in the first file

        def __init__(self, *a):
            pass

        def last_fingerprint(self, files):
            return "v1", self.fingerprint, None

    monkeypatch.setattr(vo, "OfsGrid", Grid)
    monkeypatch.setattr(vo, "schedule", lambda m, s, e: [])
    monkeypatch.setattr(vo, "sample_step_h", lambda m: 1)
    cells = {"A": (0, 0), "B": (0, 1), "C": (0, 0), "D": (0, 2)}
    drift = {"A": (1.732, 1.732), "B": (1.9, 1.9),
             "C": (1.732, 1.745),   # C's scored cells drift 1.3 cm away in the window
             "D": (1.731, 1.733)}   # D: only cells scored later in the window
    monkeypatch.setattr(vo, "region_series", lambda mid, grid, gauges, files, w: (
        {g["id"]: g["id"] for g in gauges}, {"v1": 0}, {"offset_changed": 0, "grid_changed": 0}))
    monkeypatch.setattr(vo, "pick_cell", lambda s, grid: {"t": t, "v": obs - 0.367 - 0.0, "lat": 59.0,
                                                          "lon": -154.0, "km": 1.0, "cell": cells[s],
                                                          "off_range": drift.get(s)})
    monkeypatch.setattr(gauge_obs, "observations", lambda g, s, e, c: (t, obs, {"MLLW"}))
    reason = "NOAA offset below the CO-OPS datum sheet value here"
    gauges = [{"id": k, "source": "coops", "datum": "MLLW", "use": True, "accept_low": reason,
               "accept_low_max_m": 0.15, "accept_low_offset_m": 1.732} for k in ("A", "B", "C", "D")]
    start = datetime(2026, 11, 23, tzinfo=timezone.utc)
    res = vo.validate_region("ciofs", {}, gauges, start, start + timedelta(days=30), None, 1)
    a, b, c, d = res["gauges"]
    assert d["verdict"] == "pass" and d["cell_offset_m"] is None and d["cell_offset_range_m"] == [1.731, 1.733]
    assert c["verdict"] == "fail" and c["cell_offset_range_m"] == [1.732, 1.745]
    assert a["verdict"] == "pass" and a["accepted_low"] == reason and a["cell_offset_m"] == 1.732
    assert a["cell_offset_range_m"] == [1.732, 1.732]
    assert b["verdict"] == "fail" and b["cell_offset_m"] == 1.9
    assert b["reasons"][-1].startswith("accept_low not applied: offset at the cell is 1.900..1.900 m")


def test_block_means_offset_range_over_the_pooled_cells():
    z = np.zeros((2, 4))
    fld = np.array([[1.0, 1.2, 2.0, 2.0], [1.1, 9.0, 2.0, 2.0]])
    u = np.ones((2, 4))
    u[1, 1] = np.nan                     # not pooled: its 9.0 offset is not in the range
    means, lo, hi = vo.block_means(fld, z, u, u, np.ones((2, 4), bool), None, 2, 0.3, offsets=True)
    assert np.allclose(means, [[1.1, 2.0]]) and np.allclose(lo, [[1.0, 2.0]]) and np.allclose(hi, [[1.2, 2.0]])
    assert np.array_equal(vo.block_means(fld, z, u, u, np.ones((2, 4), bool), None, 2, 0.3), means)


def test_region_series_offset_range_spans_the_window(monkeypatch):
    """A cell's offset that drifts (or a cell that only gets water later) is
    in the range the accept_low_offset_m check uses."""
    class Grid:
        ps, min_depth, depth = 1, 0.3, None
        offset = np.array([[1.0]], dtype=np.float32)

        def candidates(self, g):
            return {"window": (0, 1, 0, 1), "block0": (0, 0), "cells": [(0, 0, 0.5)]}

        def same_grid(self, w, geo):
            return True

    def got(off):
        a = (np.array([[off]]), np.zeros((1, 1)), np.ones((1, 1)), np.ones((1, 1)), np.ones((1, 1), bool),
             (None, None, None))
        return [a], "v1"
    files = [(datetime(2026, 12, 1), "00", h, 3600.0 * h) for h in (1, 2)]
    monkeypatch.setattr(vo, "_read_all", lambda f, j, w: zip(files, [got(1.0), got(1.014)]))
    series, _, _ = vo.region_series("ciofs", Grid(), [{"id": "A"}], files, 1)
    assert np.allclose(series["A"]["off_range"], [[1.0, 1.014]])
    class G2:
        lat_p, lon_p = np.array([[59.0]]), np.array([[-154.0]])
    ms = vo.pick_cell(series["A"], G2)
    assert ms["off_range"] == pytest.approx((1.0, 1.014))


def test_binding_problem_against_the_report():
    fp = {"cells": 4, "deep_m": 10.0, "tile_stats": ["mean", "min", "max"], "min_m": 0.5, "max_m": 0.6,
          "tiles": [[[0.55, 0.5, 0.6]]], "grid_sha256": "abc"}
    entry = {"verdict": "pass", "binding": "ok", "field": "zetatomllw", "vertical_datum": "mllw",
             "datum_method": "provider_field", "model_version": "nosofs.v3.6.18", "datum_offset": fp}
    report = {"end": "2026-12-23T00:00:00+00:00", "regions": {"cbofs": entry}}
    now = datetime(2027, 1, 10, tzinfo=timezone.utc)
    assert vo.binding_problem("cbofs", "nosofs.v3.6.18", fp, report, now) is None
    # A pass expires PASS_MAX_AGE_DAYS after its window.
    late = datetime(2027, 12, 24, tzinfo=timezone.utc)
    assert vo.binding_problem("cbofs", "nosofs.v3.6.18", fp, report, late).startswith("no validated pass")
    assert vo.binding_problem("cbofs", "nosofs.v3.6.18", fp, {"regions": report["regions"]}, now) is not None
    near = {**fp, "tiles": [[[0.553, 0.5, 0.6]]]}
    assert vo.binding_problem("cbofs", "nosofs.v3.6.18", near, report, now) is None      # within 5 mm
    assert "model version" in vo.binding_problem("cbofs", "nosofs.v3.7.0", fp, report, now)
    assert "differs" in vo.binding_problem("cbofs", "nosofs.v3.6.18", {**fp, "grid_sha256": "x"}, report, now)
    assert "differs" in vo.binding_problem("cbofs", "nosofs.v3.6.18", {**fp, "max_m": 0.7}, report, now)
    for bad in ({"verdict": "fail"}, {"binding": "mixed versions"}, {"field": "zeta"},
                {"vertical_datum": "lwd"}, {"model_version": None}, {"datum_offset": None}):
        r = {**report, "regions": {"cbofs": {**entry, **bad}}}
        assert vo.binding_problem("cbofs", "nosofs.v3.6.18", fp, r, now).startswith("no validated pass")
    assert vo.binding_problem("dbofs", "nosofs.v3.6.18", fp, report, now).startswith("no validated pass")
    for junk in ({"regions": []}, [], None, {**report, "end": "soon"}, {**report, "end": "2027-03-01"}):
        assert vo.passed("cbofs", junk, now) is None       # last: a window ending in the future
    assert vo.passed("cbofs", report, datetime(2027, 1, 10)) is not None   # a naive time is UTC


def test_committed_report_passes_for_the_configured_regions():
    report = vo.load_report()
    import generate_ofs_gribs as gofs
    now = datetime.fromisoformat(report["end"]) + timedelta(days=1)   # fixed: see the catalog test
    for mid, m in gofs.MODELS.items():
        assert (vo.passed(mid, report, now) is not None) == (m["vertical_datum"] != "model_native"), mid
    # Passes expire: the report must be re-run within PASS_MAX_AGE_DAYS.
    end = datetime.fromisoformat(report["end"])
    assert vo.passed("cbofs", report, end + timedelta(days=vo.ofs_validation.PASS_MAX_AGE_DAYS + 1)) is None
