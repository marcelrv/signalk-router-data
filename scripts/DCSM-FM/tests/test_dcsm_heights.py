# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
"""The DCSM-FM tide height producer."""
import json
import os
import sys

import netCDF4
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import dcsm_heights as dh  # noqa: E402
import rws_gauges  # noqa: E402
import validate_heights as vh  # noqa: E402
from dcsm_to_utcef import Record, choose_constituents, design_matrix  # noqa: E402

TABLE = json.loads(rws_gauges.TABLE.read_text())


def test_lattice_covers_the_region_on_round_positions():
    g = dh.lattice([4.55, 52.88, 7.35, 53.72])
    assert g == {"lon0": 4.545, "lat0": 52.8795, "dlon": 0.0075, "dlat": 0.0045, "nx": 375, "ny": 188}
    assert g["lon0"] + (g["nx"] - 1) * g["dlon"] >= 7.35 and g["lat0"] + (g["ny"] - 1) * g["dlat"] >= 53.72


def test_resample_interpolates_vectors_and_not_across_gaps():
    P = np.array([[0, 0], [400, 0], [0, 400], [5000, 0], [5400, 0], [5000, 400]], float)
    z = np.vstack([0.5 * np.exp(-1j * np.radians([350, 10, 0, 90, 90, 90])), np.zeros(6)])
    Q, high, spacing = np.array([[200.0, 0.0], [2000.0, 100.0]]), np.ones(6), np.full(6, 400.0)
    out = dh.resample(P, z, Q, high, spacing)
    assert abs(np.degrees(np.angle(out[0, 0]))) < 1e-6  # halfway 350 and 10 is 0, not 180
    assert out[0, 1] == z[0, 1]                         # the long triangle is not used: nearest point
    high[1] = 0.5  # another water, behind a dam
    assert dh.resample(P, z, Q, high, spacing)[0, 0] in z[0, :2]
    high[1] = 1.0
    inside = np.array([[120.0, 120.0]])
    for row, other in ((0, 0.5 * np.exp(-1j)), (1, 0.4)):  # as high at another time, or another level
        for vertex in range(3):
            changed = z.copy()
            changed[row, vertex] = other
            got = dh.resample(P, changed, inside, high, spacing)[:, 0]
            assert any((got == changed[:, k]).all() for k in range(3))


def test_the_currents_file_is_not_overwritten(tmp_path, monkeypatch, capsys):
    path = tmp_path / "x.utcef"
    path.write_text("currents")
    monkeypatch.setattr(sys, "argv", ["x", "--file", str(path), "--region", "delta", "--out", str(tmp_path)])
    with pytest.raises(SystemExit):
        dh.main()
    assert "overwrite" in capsys.readouterr().err and path.read_text() == "currents"
    monkeypatch.setattr(sys, "argv", ["x", str(path), "--fit", "x", "--plugin-dist", "x", "--currents", str(path)])
    with pytest.raises(SystemExit):
        vh.main()
    assert "--currents" in capsys.readouterr().err


def line(n):
    return np.column_stack([np.arange(n) * 20.0, np.zeros(n)])


def tide(n, lag=0.0, top=1.6):
    """(T, n) level of a day and a half, hourly, one column per cell."""
    return np.repeat(top * np.cos(np.arange(37)[:, None] * 0.506 - lag), n, axis=1)


def test_flats_take_the_tide_of_their_channel():
    """Most cells are flats that keep water, as in the Dollard: their fit has a
    small tide and a high mean, and the few channels must not pass for the odd ones."""
    P = line(200)
    m2, z0, low, high = np.full(200, 0.8), np.full(200, 0.5), np.full(200, -0.3), np.full(200, 1.6)
    ch = np.arange(0, 200, 5)
    m2[ch], z0[ch], low[ch] = 1.4, 0.1, -1.5
    m2[7], z0[7], low[7] = np.nan, np.nan, np.nan  # dries
    high[13] = np.nan                              # hardly ever wet
    channel = dh.channel_cells(P, m2, z0, low, high)
    assert np.where(channel)[0].tolist() == ch.tolist()
    S = np.maximum(tide(200), low)  # NaN stays NaN
    S[:, 7] = np.where(tide(1)[:, 0] > 0.2, tide(1)[:, 0], np.nan)
    src = dh.own_channel(P, S, high, channel)
    assert src[5] == 5 and src[7] == 5 and src[8] == 10 and src[13] == -1


def test_a_basin_behind_a_dam_keeps_its_own_tide():
    P, n = line(100), np.arange(100)
    sea, lake, pond = n < 40, (n >= 80) & (n < 95), n >= 95
    m2, z0 = np.where(sea, 1.0, 0.14), np.where(sea, 0.0, 0.07)
    low, high = np.where(sea, -1.1, -0.2), np.where(sea, 1.5, 0.5)
    m2[lake], low[lake], high[lake] = 0.01, -0.2, 0.0
    m2[pond], low[pond], high[pond] = 0.5, -0.5, 1.0  # a harbour basin of a few cells
    channel = dh.channel_cells(P, m2, z0, low, high)
    assert np.array_equal(channel, n < 80)
    assert np.array_equal(dh.own_channel(P, tide(100), high, channel), np.where(n < 80, n, -1))


def test_a_flat_does_not_take_the_tide_from_across_an_island():
    """The sea is nearer and as high, but at another time."""
    P, high = line(100), np.full(100, 1.6)
    S = tide(100)
    S[:, :41] = tide(41, lag=0.8)              # 0-40 sea; 41-99 the water behind the island
    S[:, 41:50] = np.maximum(S[:, 41:50], 0.3)  # its flats
    S[:, 45] = np.nan                          # wet too seldom to tell
    S[:3, 45] = 1.6
    channel = np.ones(100, bool)
    channel[41:50] = False
    src = dh.own_channel(P, S, high, channel)
    assert src[41:50].tolist() == [50, 50, 50, 50, -1, 50, 50, 50, 50]
    S[np.where(S[:, 41] > 0.6)[0][3:], 50] = np.nan  # too few samples left to compare with
    assert dh.own_channel(P, S, high, channel)[41] == 51
    S[:, 50:] = tide(50, lag=2.0)
    assert (dh.own_channel(P, S, high, channel)[41:50] == -1).all()


def test_odd_channel_cells_are_not_used():
    P = line(60)
    m2, z0, low, high = np.full(60, 0.9), np.full(60, 0.1), np.full(60, -1.0), np.full(60, 1.2)
    m2[3], z0[10], m2[20], z0[30] = 0.05, 1.5, 0.3, -0.4
    assert np.where(~dh.channel_cells(P, m2, z0, low, high))[0].tolist() == [3, 10, 20, 30]


def test_the_record_starts_on_the_given_day(tmp_path):
    (tmp_path / "2026").mkdir()
    with netCDF4.Dataset(tmp_path / "grid.nc", "w") as d:
        d.createDimension("n", 1)
        for name in ("lat", "lon", "z"):
            d.createVariable(name, "f4", ("n",))[:] = 0
    for k, date in enumerate(("20261125", "20261126", "20261127")):
        with netCDF4.Dataset(tmp_path / "2026" / f"dcsm100m_nl_{date}.nc", "w") as d:
            d.createDimension("time", 1)
            d.createVariable("time", "i4", ("time",))[:] = k
    assert Record(tmp_path).minutes.tolist() == [0, 1, 2]
    assert Record(tmp_path, dh.day(dh.RECORD_START)).minutes.tolist() == [1, 2]
    with pytest.raises(ValueError):
        dh.day("2026-11-26")


def test_low_and_high_water():
    t = np.arange(1000)
    tide = np.sin(t / 2.0)
    dries = np.where(tide > 0, tide, np.nan)
    rain = np.where(t > 500, 5.85, np.nan)
    rare = np.where(t < 5, 2.0 + t, np.nan)
    low, high = dh.levels(np.column_stack([tide, dries, rain, rare]), np.array([1.0, 0.5, 0.5, 0.005]))
    assert low[0] < -0.98 and high[0] > 0.98 and high[1] == high[0]
    assert np.isnan(low[1:]).all() and np.isnan(high[2:]).all()


def test_cell_spacing_is_the_largest_step_to_a_neighbour():
    x, y = np.meshgrid([0.0, 100.0, 400.0], [0.0, 1000.0])
    xy = np.stack([x, y], axis=2)
    assert dh.cell_spacing(xy).tolist() == [[1000.0] * 3] * 2
    xy[1] = np.nan
    assert dh.cell_spacing(xy).tolist() == [[100.0, 300.0, 300.0], [0.0] * 3]


def test_weights_at_a_position():
    grid, index = {"lon0": 4.0, "lat0": 52.0, "dlon": 0.1, "dlat": 0.1}, {(0, 0): 7, (1, 0): 8, (1, 1): 9}
    k, w = dh.at_position(grid, index, 4.025, 52.0)
    assert dict(zip(k.tolist(), w.round(6).tolist())) == {7: 0.75, 8: 0.25}
    assert len(dh.at_position(grid, index, 4.5, 52.5)[0]) == 0


def test_gauge_values_are_carried_by_the_method_that_predicts_a_left_out_gauge_best():
    P = np.column_stack([np.arange(8) * 10000.0, np.zeros(8)])
    slope, how, e_idw, e_med = dh.spread(P, np.arange(8) * 0.02, P[[0, 7]])
    assert how == "inverse distance" and e_idw < e_med and slope[1] - slope[0] > 0.1
    level, how, e_idw, e_med = dh.spread(P, np.array([0.1, 0.1, 0.1, 0.2, 0.1, 0.1, 0.1, 0.1]), P[[3, 7]])
    assert how == "one value" and e_med < e_idw and np.allclose(level, 0.1)  # one odd gauge
    sa, _, _, _ = dh.spread(P, np.full(8, 0.1 * np.exp(-1j)), P[[0]])
    assert np.allclose(sa, 0.1 * np.exp(-1j))


@pytest.mark.parametrize("region", ["wadden", "delta"])
def test_a_short_record_gives_back_the_tide_of_the_gauges(region):
    """48 days of a gauge's tide: with NU2 and 2N2 inferred, N2 and MU2 come out right."""
    chosen = choose_constituents(48.0)[0]
    inferred = {m: r for m, r in dh.INFER.items() if m not in chosen and r in chosen}
    assert inferred == {"K2": "S2", "P1": "K1", "NU2": "N2", "2N2": "N2"}
    ratios = dh.gauge_ratios(region, TABLE, inferred)
    t = np.arange(48 * 24) * 60.0 + 29712000
    g = {"wadden": "harlingen.waddenzee", "delta": "vlissingen"}[region]
    truth = {n: a * np.exp(-1j * np.radians(p)) for n, (a, p) in TABLE["gauges"][g]["constituents"].items()
             if n in chosen or n in inferred}
    y = design_matrix(t, list(truth), {}, {})[:, 1:] @ np.array([x for z in truth.values() for x in (z.real, -z.imag)])
    coef = np.linalg.lstsq(design_matrix(t, chosen, inferred, ratios), y, rcond=None)[0]
    got = dict(zip(chosen, coef[1::2] - 1j * coef[2::2]))
    assert max(abs(got[n] - truth[n]) for n in chosen) < 0.03


def test_the_gate_finds_a_changed_file():
    n = 3
    vertical = {"chart_datum": "LAT", "datum_method": "official_grid"}
    diag = {"i": np.arange(n), "j": np.zeros(n, int), "flags": np.array([0, 0, 1]), "names": np.array(["M2"]),
            "vertical": np.array(json.dumps(vertical)), "grid": np.array(json.dumps({"lon0": 4.0}))}

    def doc(**changes):
        hg = {"i": [0, 1, 2], "j": [0, 0, 0], "flags": [0, 0, 1], "grid": {"lon0": 4.0}, "constituents": {"M2": {}},
              **changes}
        return {"metadata": {"vertical": {**vertical, **hg.pop("vertical", {})}}, "height_grid": hg}
    assert vh.check_build(doc(), diag)
    for change in ({"grid": {"lon0": 4.5}}, {"flags": [0, 0, 0]}, {"vertical": {"chart_datum": "MSL"}}, {"i": [0, 2, 1]},
                   {"vertical": {"datum_method": "tide_model_grid"}}, {"constituents": {"M2": {}, "XX9": {}}}):
        assert not vh.check_build(doc(**change), diag)


def test_the_gate_compares_with_the_model():
    n, minutes = 7, np.arange(0, 48 * 1440, 300)
    m2 = np.full(n, 1.0 + 0j)
    level = (vh.basis(minutes.astype(float), ["M2"]) @ m2[None]).real
    level += np.where(minutes > 60000, 0.6, 0.0)[:, None]  # days of wind, everywhere
    level[:, 5] = np.maximum(level[:, 5], 0.2)             # a flat that keeps water
    level[:, 6] = np.where(level[:, 6] > 0.2, level[:, 6], np.nan)
    diag = {"flags": np.array([0] * 5 + [1, 1]), "sep": np.full(n, 1.0), "level_minutes": minutes,
            "cell_level": dh.millimetres(level)}
    h0 = np.full(n, 1.0)
    assert vh.check_model(h0, {"M2": m2}, diag)
    lowest = np.argsort(level[:, 0])
    for dry, ok in ((8, True), (60, False)):  # a channel may miss a few samples, not dry
        cells = diag["cell_level"].copy()
        cells[lowest[:dry], 0] = dh.DRY
        assert vh.check_model(h0, {"M2": m2}, {**diag, "cell_level": cells}) == ok
    for node, z in ((1, 0.3), (1, np.exp(-0.9j)), (5, np.exp(-0.9j)), (6, np.exp(-0.9j))):
        other = m2.copy()
        other[node] = z  # the tide of another water: smaller, or as high at another time
        assert not vh.check_model(h0, {"M2": other}, diag)
    for z, shift in ((0.3, 0), (np.exp(-0.9j), 0), (1, 1.0)):  # wrong at every node
        assert not vh.check_model(h0 + shift, {"M2": m2 * z}, diag)
    h0[2] = np.nan
    assert not vh.check_model(h0, {"M2": m2}, diag)


def gauge(lon, region="delta"):
    return {**TABLE["gauges"]["vlissingen"], "lon": lon, "lat": 51.44, "region": region}


def constants_of(g):
    return {n: a * np.exp(-1j * np.radians(p)) for n, (a, p) in g["constituents"].items()}


def test_the_gauges_check(tmp_path, monkeypatch, capsys):
    """near and off have nodes, far lies outside the box of the nodes, else is another region's."""
    gauges = {"near": gauge(3.6), "off": gauge(3.7), "far": gauge(4.0), "else": gauge(6.0, "wadden")}
    (tmp_path / "t.json").write_text(json.dumps({"year": 2026, "gauges": gauges}))
    monkeypatch.setattr(vh, "TABLE", tmp_path / "t.json")
    truth, t = constants_of(gauges["near"]), np.arange(0, 60 * 1440, 60.0) + 29712000
    for code in ("near", "off"):
        path = rws_gauges.series_file(tmp_path, code, 2026)
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(path, t=t, h=(vh.basis(t, truth) @ np.array(list(truth.values()))).real)
    i, j = [0, 1, 10, 11], [0, 0, 0, 0]
    grid = {"lon0": 3.595, "lat0": 51.44, "dlon": 0.01, "dlat": 0.01, "nx": 12, "ny": 1}
    lon = 3.595 + np.array(i) * 0.01
    surface = vh.msl_lat_surface.read(vh.HERE.parents[1] / "datums" / "msl-lat.gz")[1]
    level = vh.msl_lat_surface.separation(surface, np.full(4, 51.44), lon)

    def check(not_represented, h0=level, factor=1.0):
        constants = {n: np.full(4, z) * np.array([1, 1, factor, factor]) for n, z in truth.items()}
        doc = {"metadata": {"region": {"bbox": [3.595, 51.44, 3.705, 51.44]}, "vertical": {
                   "validation": {"gauges_not_represented": not_represented}}},
               "height_grid": {"grid": grid, "i": i, "j": j, **vh.height_grid.encode(h0, constants)}}
        ok = vh.compare_gauges(doc, h0, constants, tmp_path, vh.LocalXY(51.44))
        return ok, capsys.readouterr().out

    ok, out = check(["far"])
    assert ok and "none of 2" in out and "else" not in out
    ok, out = check([])
    assert not ok and "[gauges]: far of 3" in out
    ok, out = check(["far"], factor=0.5)
    assert not ok and "[gauges]: off of 2" in out
    assert check(["far", "off"], factor=0.5)[0]
    assert not check(["far"], h0=level + 0.1)[0]
    assert not check(["far", "near", "off"])[0]  # nothing left to check


def test_a_build_lists_the_gauges_it_does_not_use(monkeypatch, capsys):
    """near and also fit, misfit has another tide, far has no node; one usable gauge is not enough."""
    box = [3.59, 51.42, 3.72, 51.46]
    monkeypatch.setitem(dh.REGIONS, "delta", {**dh.REGIONS["delta"], "bbox": box})
    gauges = {"near": gauge(3.6), "also": gauge(3.7), "misfit": gauge(3.65), "far": gauge(4.0), "else": gauge(6.0, "wadden")}
    gauges["misfit"]["constituents"] = {n: [a * 0.2, p] for n, (a, p) in gauges["near"]["constituents"].items()}
    lon, lat = (x.ravel() for x in np.meshgrid(np.arange(3.58, 3.73, 0.004), np.arange(51.41, 51.47, 0.003)))
    names, n = [c for c in rws_gauges.FITTED if c != "SA"], len(lon)
    P, truth = dh.LocalXY(np.mean(box[1::2]))(lon, lat), constants_of(gauges["near"])
    fit = {"G": P, "G_cell": np.arange(n), "P": P, "spacing": np.full(n, 340.0), "src": np.arange(n), "high": np.ones(n),
           "channel": np.ones(n, bool), "comp": np.array([np.full(n, truth[c]) for c in names]), "z0": np.zeros(n),
           "S": np.zeros((10, n)), "chosen": names, "inferred": {}}
    monkeypatch.setattr(dh, "fit_cells", lambda *a: fit)
    surface = dh.msl_lat_surface.read(dh.ROOT / "datums" / "msl-lat.gz")[1]
    b = dh.build("delta", None, {"year": 2026, "gauges": gauges}, surface)
    assert b["not_represented"] == ["far", "misfit"] and [r["code"] for r in b["good"]] == ["near", "also"]
    del gauges["also"]
    capsys.readouterr()
    with pytest.raises(SystemExit, match="1 usable gauges"):
        dh.build("delta", None, {"year": 2026, "gauges": gauges}, surface)
    assert "misfit" in capsys.readouterr().out  # the reason is shown first


def test_the_gauge_table():
    assert set(TABLE["gauges"]) == {c for codes in rws_gauges.GAUGES.values() for c in codes}
    for g in TABLE["gauges"].values():
        assert set(g["constituents"]) == set(rws_gauges.FITTED)
        assert 0.05 < g["constituents"]["SA"][0] < 0.13 and abs(g["mean_above_nap"]) < 0.25


def test_the_answer_of_the_rws_service():
    def value(time, cm):
        return {"Tijdstip": time, "Meetwaarde": {"Waarde_Numeriek": cm}}
    doc = {"WaarnemingenLijst": [
        {"AquoMetadata": {"ProcesType": "meting"}, "Locatie": {"Lat": 0, "Lon": 0},
         "MetingenLijst": [value("2026-01-01T01:00:00.000+01:00", 999.0)]},
        {"AquoMetadata": {"ProcesType": "astronomisch"}, "Locatie": {"Lat": 53.0, "Lon": 5.0},
         "MetingenLijst": [value("2026-01-01T02:00:00.000+01:00", -50.0), value("2026-01-01T01:00:00.000+01:00", 120.0),
                           value("2026-01-01T01:10:00.000+01:00", 1.0),
                           value("2026-01-01T03:00:00.000+01:00", 999999999.0)]}]}
    lat, lon, t, h = rws_gauges.parse(doc)
    assert (lat, lon) == (53.0, 5.0) and h.tolist() == [1.2, -0.5] and t[1] - t[0] == 60
    assert t[0] * 60 == 1767225600  # 2026-01-01 00:00 UTC
    with pytest.raises(ValueError):
        rws_gauges.parse({"WaarnemingenLijst": []})
