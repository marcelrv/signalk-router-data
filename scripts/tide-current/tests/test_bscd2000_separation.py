# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""BSCD2000 separation for the CMEMS BAL water level (#52): the vocabulary, the
gauge-offset grid without a surface, the second separation source, the BAL
gauges and the offset fit (bal_datum_offsets.py)."""

from datetime import datetime, timedelta, timezone

import numpy as np
import pytest

import bal_datum_offsets as bdo
import datum_separation as ds
import gauge_obs
import generate_datum_separation as gds
import generate_index as gi
import validate_datum as vd
from datum_vocab import CHART_DATUMS, DATUM_METHODS, DATUM_S100, DATUM_TAGS, METHODS_FOR_DATUM


# --- vocabulary ------------------------------------------------------------------

def test_bscd2000_is_a_chart_datum_reached_only_by_gauge_offsets():
    assert DATUM_TAGS["bscd2000"] == "bscd2000"
    assert DATUM_S100["bscd2000"] == "balticSeaChartDatum2000"  # IHO GI Registry chart datum 44
    assert "bscd2000" in CHART_DATUMS
    assert "gauge_offsets" in DATUM_METHODS
    assert METHODS_FOR_DATUM["bscd2000"] == ("gauge_offsets",)
    # no other datum takes gauge_offsets, so it never stands for a LAT grid
    assert [d for d, ms in METHODS_FOR_DATUM.items() if "gauge_offsets" in ms] == ["bscd2000"]


@pytest.mark.parametrize("name,ok", [
    ("BSCD2000(RH2000)", True), ("BSCD2000(N2000)", True), ("BSCD2000(EH2000)", True),
    ("BSCD2000(LAS2000,5)", True), ("BSCD2000(PL-EVRF2007-NH)", True), ("BSCD2000(DVR90)", True),
    (" bscd2000(rh2000) ", True), ("MSL", False), ("BHS77", False), ("", False), (None, False),
])
def test_is_bscd2000(name, ok):
    assert gauge_obs.is_bscd2000(name) is ok


def test_bal_insitu_is_in_its_own_bucket():
    assert gauge_obs.insitu_base("BAL").endswith("/mdl-native-08/native")
    for product in ("IBI", "MED", "NWS"):
        assert gauge_obs.insitu_base(product) == gauge_obs.INSITU_BASE
    assert "BAL" in gauge_obs.INSITU_PRODUCTS


def test_bal_insitu_files_come_from_the_bal_bucket(monkeypatch):
    urls = []
    monkeypatch.setattr(gauge_obs, "insitu_index", lambda product, kind, cache_dir=None: [
        {"file_name": f"{product}/latest/20261201/BO_TS_TG_Kemi_20261201.nc"}])
    monkeypatch.setattr(gauge_obs, "_cached", lambda url, cache_dir, name, *a: urls.append(url) or b"")
    monkeypatch.setattr(gauge_obs, "read_insitu_file", lambda data: ([], [], None))
    day = datetime(2026, 12, 1, tzinfo=timezone.utc)
    gauge_obs.cmems_insitu({"product": "BAL", "platform": "BO_TS_TG_Kemi"}, day, day.replace(hour=12), "/c")
    assert urls == [f"{gauge_obs.insitu_base('BAL')}/BAL/latest/20261201/BO_TS_TG_Kemi_20261201.nc"]


# --- the generator -----------------------------------------------------------------

def test_bal_targets_bscd2000_and_dcsm_stays_on_lat():
    assert gds.target_of("cmems_bal") == ("bscd2000", "gauge_offsets")
    assert gds.target_of("rws_dcsm") == ("lat", "official_grid")
    assert gds.GAUGE_OFFSETS["cmems_bal"][0] is None
    assert gds.sep_filename("bal_kattegat", "model_native", "ab" * 32, "bscd2000") == \
        "bal_kattegat_sep_native_bscd2000_abababababab.grb2"
    assert gds.sep_filename("r", "msl", "cd" * 32) == "r_sep_msl_lat_cdcdcdcdcdcd.grb2"


def test_bal_pin_is_checked_for_new_versions():
    m = gds.cmems_pin("cmems_bal")
    assert m["variable"] == "sla" and m["water_level"] == "cmems_mod_bal_phy_anfc_PT1H-i"

    def listing(*names):
        return [f"native/{m['product']}/{n}/" for n in names]

    assert gds.version_problems(m, listing("cmems_mod_bal_phy_anfc_PT1H-i_202611")) == []
    assert gds.version_problems(m, listing("cmems_mod_bal_phy_anfc_PT1H-i_202611",
                                           "cmems_mod_bal_phy_anfc_PT1H-i_202711")) != []
    # a newer static or monthly dataset does not matter: the offsets bind only the water level
    assert gds.version_problems(m, listing("cmems_mod_bal_phy_anfc_PT1H-i_202611",
                                           "cmems_mod_bal_phy_anfc_static_202711")) == []


def test_gauge_only_grid_is_the_idw_of_all_gauges():
    table = {"gauges": [
        {"lat": 60.0, "lon": 20.0, "offset_m": 0.10, "regions": ["a"]},
        {"lat": 60.0, "lon": 21.0, "offset_m": 0.20, "regions": ["a"]},
        {"lat": 61.0, "lon": 20.0, "offset_m": 0.30, "regions": ["a"]},
        {"lat": 65.0, "lon": 25.0, "offset_m": 0.00, "regions": ["b"]},
    ]}
    lats, lons = np.meshgrid(np.array([60.0, 60.5]), np.array([20.0, 20.5]), indexing="ij")
    sep = gds.gauge_only_grid(lats, lons, table, "a")
    assert sep.shape == lats.shape and np.isfinite(sep).all()
    assert sep[0, 0] == pytest.approx(0.10, abs=1e-3)  # on a gauge: its own offset
    assert 0.0 < sep[1, 1] < 0.3
    with pytest.raises(ValueError, match="1 gauge offsets in the region"):
        gds.gauge_only_grid(lats, lons, table, "b")


# --- catalog: one source per target datum -------------------------------------------

OFFSETS_END = (datetime.now(timezone.utc).replace(microsecond=0) - timedelta(days=60)).isoformat()


def _grid(rid, src, to, frm="model_native", method=None):
    sha = (rid.encode().hex() * 64)[:64]
    return {"region_id": rid, "currents_source_id": src, "from_datum": frm, "to_datum": to,
            "datum_method": method or ("gauge_offsets" if to == "bscd2000" else "tide_model_grid"),
            "filename": f"{rid}_sep_{DATUM_TAGS[frm]}_{DATUM_TAGS[to]}_{sha[:12]}.grb2",
            "sha256": sha, "size_bytes": 10, "mdt": None,
            "bounds": {"min_lat": 55.0, "max_lat": 56.0, "min_lon": 10.0, "max_lon": 11.0},
            **({"gauge_offsets": {"file": "t.json", "sha256": "0" * 64, "window_end": OFFSETS_END}}
               if to == "bscd2000" else {})}


MIXED = {"surface_attribution": "Surface credit",
         "grids": [_grid("ibi_x", "cmems_ibi", "lat"), _grid("bal_x", "cmems_bal", "bscd2000")]}


def test_each_target_datum_gets_its_own_source():
    lat = ds.source(MIXED, validation={"regions": {}})
    bal = ds.source(MIXED, validation={"regions": {}}, to_datum="bscd2000")
    assert lat["id"] == "lat_separation" and [f["region_id"] for f in lat["files"]] == ["ibi_x"]
    assert bal["id"] == "bscd2000_separation" and [f["region_id"] for f in bal["files"]] == ["bal_x"]
    assert "bscd2000" in bal["tags"] and "lat" not in bal["tags"]
    assert "Surface credit" not in bal["description"] and "Surface credit" in lat["description"]
    assert ds.BAL_NOTE in bal["description"] and ds.BAL_NOTE not in lat["description"]
    assert "10.48670/moi-00010" in bal["description"] and "10.48670/moi-00032" in bal["description"]
    for src in (lat, bal):
        assert gi.validate_source(src, src["id"]) == []
    assert ds.source({"grids": [MIXED["grids"][0]]}, validation={"regions": {}}, to_datum="bscd2000") is None


def test_a_conversion_points_at_the_source_of_its_target_datum(monkeypatch):
    monkeypatch.setattr(ds, "published", lambda to_datum="lat": True)
    assert ds.conversions_for("cmems_bal", "bal_x", "model_native", MIXED) == [
        {"to_datum": "bscd2000", "source_id": "bscd2000_separation", "region_id": "bal_x"}]
    assert ds.conversions_for("cmems_ibi", "ibi_x", "model_native", MIXED) == [
        {"to_datum": "lat", "source_id": "lat_separation", "region_id": "ibi_x"}]


def test_validated_against_the_report_of_its_target_datum(monkeypatch):
    bal = MIXED["grids"][1]
    end = datetime.now(timezone.utc).replace(microsecond=0) - timedelta(days=30)
    reports = {"lat": {"regions": {}},
               "bscd2000": {"end": end.isoformat(),
                            "regions": {"bal_x": {"verdict": "pass", "sha256": bal["sha256"]}}}}
    monkeypatch.setattr(ds, "load_validation", lambda path=None, to_datum="lat": reports[to_datum])
    assert ds.is_validated(bal) is True
    assert ds.is_validated(MIXED["grids"][0]) is False
    src = ds.source(MIXED, to_datum="bscd2000")
    assert [f["datum_validated"] for f in src["files"]] == [True]


def test_a_bscd2000_pass_expires_with_land_uplift():
    table_end = datetime(2026, 11, 1, tzinfo=timezone.utc)
    bal = {**MIXED["grids"][1], "gauge_offsets": {"file": "t.json", "sha256": "0" * 64,
                                                  "window_end": table_end.isoformat()}}
    end = datetime(2026, 12, 24, tzinfo=timezone.utc)
    rep = {"end": end.isoformat(), "regions": {"bal_x": {"verdict": "pass", "sha256": bal["sha256"]}}}
    # counted from the offsets' window, which ends before the check's: a later re-check does not extend it
    assert ds.is_validated(bal, rep, now=table_end + timedelta(days=548)) is True
    assert ds.is_validated(bal, rep, now=table_end + timedelta(days=549)) is False
    # and from the check's window, should that be the older one
    old = {**rep, "end": datetime(2026, 10, 1, tzinfo=timezone.utc).isoformat()}
    assert ds.is_validated(bal, old, now=table_end + timedelta(days=530)) is False
    assert ds.is_validated(bal, {"regions": rep["regions"]}, now=end) is False  # no window, no pass
    no_end = {**bal, "gauge_offsets": {"file": "t.json", "sha256": "0" * 64}}
    assert ds.is_validated(no_end, rep, now=end) is False
    # a LAT pass has no such limit
    lat = MIXED["grids"][0]
    lat_rep = {"regions": {"ibi_x": {"verdict": "pass", "sha256": lat["sha256"]}}}
    assert ds.is_validated(lat, lat_rep, now=end + timedelta(days=5000)) is True


def test_an_old_offsets_table_is_refused():
    table = {"window": {"end": "2026-11-01T00:00:00+00:00"}}
    end = datetime(2026, 11, 1, tzinfo=timezone.utc)
    assert gds.table_too_old("cmems_bal", table, now=end + timedelta(days=548)) is None
    assert "refit" in gds.table_too_old("cmems_bal", table, now=end + timedelta(days=549))
    assert gds.table_too_old("rws_dcsm", table, now=end + timedelta(days=5000)) is None


def test_bal_waters_off_bscd2000_get_no_separation():
    table = {"gauges": [{"lat": 59.5 + k * 0.1, "lon": 24.0 + k, "offset_m": 0.1, "regions": ["bal_gulf_of_finland"]}
                        for k in range(3)]}
    pts = {"Helsinki": (60.15, 24.95), "Sillamae (EE)": (59.42, 27.75), "Hamina": (60.55, 27.2),
           "Kronstadt": (59.99, 29.77), "Gogland": (60.05, 26.97), "Vyborg Bay": (60.6, 28.5),
           "Narva Bay (RU side)": (59.6, 28.1), "off Tyuters (RU)": (59.7, 27.2),
           "off Kurgalsky (RU)": (59.7, 27.8), "Kunda (EE)": (59.52, 26.54), "Toila offing (EE)": (59.5, 27.5)}
    lats = np.array([p[0] for p in pts.values()])
    lons = np.array([p[1] for p in pts.values()])
    sep = gds.gauge_only_grid(lats, lons, table, "bal_gulf_of_finland")
    got = dict(zip(pts, np.isfinite(sep)))
    assert got == {"Helsinki": True, "Sillamae (EE)": True, "Hamina": True, "Kronstadt": False,
                   "Gogland": False, "Vyborg Bay": False, "Narva Bay (RU side)": False,
                   "off Tyuters (RU)": False, "off Kurgalsky (RU)": False, "Kunda (EE)": True,
                   "Toila offing (EE)": True}
    keep = gds.outside_no_separation("bal_poland_lithuania", np.array([54.5, 54.7, 55.7, 54.6, 54.8, 54.0, 54.05]),
                                     np.array([18.6, 19.9, 21.1, 19.3, 14.4, 14.5, 14.32]))
    # Gdansk kept; Kaliningrad, Klaipeda, the Russian gulf, Adlergrund, off Usedom cut; Wolin kept
    assert keep.tolist() == [True, False, False, False, False, True, False]
    assert gds.outside_no_separation("bal_hano_bornholm", np.array([54.9, 55.1]), np.array([14.55, 14.69])).tolist() \
        == [False, True]  # Adlergrund cut, Ronne kept
    keep = gds.outside_no_separation("bal_riga_estonia", np.array([55.9, 56.5]), np.array([21.05, 21.0]))
    assert keep.tolist() == [False, True]  # Palanga cut, Liepaja kept


def test_the_index_resolves_a_conversion_to_bscd2000():
    bal = ds.source(MIXED, validation={"regions": {}}, to_datum="bscd2000")
    cur = {"id": "cmems_bal", "type": "grib2", "files": [{"region_id": "bal_x"}]}
    wl = {"id": "cmems_bal_waterlevel", "type": gi.WATERLEVEL_TYPE, "currents_source_id": "cmems_bal",
          "vertical_datum": "model_native", "datum_method": "raw",
          "files": [{"region_id": "bal_x", "currents_region_id": "bal_x",
                     "datum_conversions": [{"to_datum": "bscd2000", "source_id": "bscd2000_separation",
                                            "region_id": "bal_x"}]}]}
    kept, problems = gi.check_cross_source([cur, wl, bal])
    assert problems == [] and wl in kept
    # pointing the BAL file at the LAT source does not resolve
    wl["files"][0]["datum_conversions"][0]["source_id"] = "lat_separation"
    lat = ds.source(MIXED, validation={"regions": {}})
    kept, problems = gi.check_cross_source([cur, wl, bal, lat])
    assert wl not in kept and problems


# --- validation ---------------------------------------------------------------------

def test_bscd2000_grids_have_the_official_floor():
    t = np.arange(0, 30 * 86400, 3600.0)
    obs = 0.2 * np.sin(t / 40000.0)
    row = vd.score(t, obs - 0.30, t, obs, t.size, "gauge offsets", None, min_bias=-vd.OFFICIAL_MIN_M)
    assert row["verdict"] == "pass" and row["min_bias_m"] == -vd.OFFICIAL_MIN_M
    assert "sep_surface_m" not in row
    row = vd.score(t, obs + 0.12, t, obs, t.size, "gauge offsets", None, min_bias=-vd.OFFICIAL_MIN_M)
    assert row["verdict"] == "fail"  # too much water


# --- the offset fit -----------------------------------------------------------------

def test_month_starts_and_monthly_means():
    edges = bdo.month_starts(datetime(2025, 11, 1, tzinfo=timezone.utc), 3)
    assert [f"{e:%Y-%m}" for e in edges] == ["2025-11", "2025-12", "2026-01", "2026-02"]
    t = np.arange(edges[0].timestamp(), edges[-1].timestamp(), 3600.0)
    d = np.where(t < edges[1].timestamp(), 0.1, 0.3)
    keep = (t < edges[2].timestamp()) | (t >= edges[2].timestamp() + 20 * 86400)  # January: 11 of 31 days
    months = bdo.monthly_means(t[keep], d[keep], edges)
    assert [(m, round(v, 3)) for m, v, _ in months] == [("2025-11", 0.1), ("2025-12", 0.3)]


def test_offset_is_the_lowest_month(monkeypatch):
    edges = bdo.month_starts(datetime(2025, 11, 1, tzinfo=timezone.utc), 12)
    t = np.arange(edges[0].timestamp(), edges[-1].timestamp(), 3600.0)
    month = np.searchsorted([e.timestamp() for e in edges], t, side="right") - 1
    sla = 0.05 * np.sin(t / 30000.0)
    obs = sla + 0.20 + 0.01 * month  # obs - sla: 0.20 in the first month up to 0.31

    class Model:
        def series(self, gauge, grid, start, end):
            return {"t": t, "v": sla, "lat": 60.0, "lon": 20.0, "km": 0.5}

    monkeypatch.setattr(gauge_obs, "observations", lambda g, s, e, c: (t, obs, {"BSCD2000(RH2000)"}))
    g = {"id": "G", "platform": "BO_TS_TG_G", "lat": 60.0, "lon": 20.0, "datum": "BSCD2000(RH2000)"}
    row, why = bdo.gauge_row(Model(), None, g, edges, None)
    assert why is None and len(row["months"]) == 12
    assert row["offset_m"] == pytest.approx(0.20, abs=1e-3)
    assert row["mean_m"] == pytest.approx(0.255, abs=1e-3)
    # another datum in the window is refused
    monkeypatch.setattr(gauge_obs, "observations", lambda g, s, e, c: (t, obs, {"BSCD2000(RH2000)", "RH2000"}))
    assert bdo.gauge_row(Model(), None, g, edges, None)[0] is None


def test_leave_one_out_flags_a_gauge_its_neighbours_overstate():
    rows = [{"id": "a", "lat": 60.0, "lon": 20.0, "offset_m": 0.10, "mean_m": 0.15},
            {"id": "b", "lat": 60.0, "lon": 20.2, "offset_m": 0.10, "mean_m": 0.15},
            {"id": "c", "lat": 60.1, "lon": 20.1, "offset_m": 0.10, "mean_m": 0.15},
            {"id": "d", "lat": 60.05, "lon": 20.1, "offset_m": -0.10, "mean_m": -0.05}]
    loo = {x["id"]: x for x in bdo.leave_one_out(rows)}
    assert loo["d"]["offset_loo_m"] == pytest.approx(0.10, abs=1e-6)
    assert loo["d"]["loo_m"] == pytest.approx(0.20, abs=1e-6)
    assert loo["d"]["loo_m"] > vd.BIAS_MAX
    assert loo["a"]["loo_m"] < vd.BIAS_MAX


def test_gauges_of_counts_a_gauge_once_and_names_its_regions():
    regions = {"bal_a": [{"id": "X", "platform": "P1"}, {"id": "Y", "platform": "P2", "use": False}],
               "bal_b": [{"id": "X", "platform": "P1"}],
               "ibi_c": [{"id": "Z", "platform": "P3"}]}
    gauges, member = bdo.gauges_of(regions)
    assert [g["platform"] for g in gauges] == ["P1"]
    assert member == {"P1": ["bal_a", "bal_b"]}


def _fit_world(monkeypatch, offsets):
    """Fake model and gauges for bal_datum_offsets.main(): gauge -> (lat, lon, obs - sla)."""
    edges = bdo.month_starts(datetime(2025, 11, 1, tzinfo=timezone.utc), 12)
    t = np.arange(edges[0].timestamp(), edges[-1].timestamp(), 3600.0)

    class Model:
        lat, lon = np.array([59.0, 60.0]), np.array([20.0, 21.0])

        def __init__(self, source_id):
            pass

        def series(self, gauge, grid, start, end):
            return {"t": t, "v": np.zeros(t.size), "lat": gauge["lat"], "lon": gauge["lon"], "km": 0.1}

    monkeypatch.setattr(vd, "Cmems", Model)
    monkeypatch.setattr(gauge_obs, "observations", lambda g, s, e, c: (
        t, np.full(t.size, offsets[g["id"]][2]), {g["datum"]}))
    return {"bal_a": [{"id": k, "platform": f"BO_TS_TG_{k}", "lat": la, "lon": lo, "datum": d,
                       "source": "cmems_insitu", "product": "BAL", "use": True}
                      for k, (la, lo, _, d) in ((k, (*v[:3], v[3] if len(v) > 3 else "BSCD2000(RH2000)"))
                                               for k, v in offsets.items())]}


def _run_fit(tmp_path, monkeypatch, regions):
    import json
    import sys
    gauges = tmp_path / "gauges.json"
    gauges.write_text(json.dumps({"regions": regions}))
    out = tmp_path / "offsets.json"
    monkeypatch.setattr(sys, "argv", ["bal_datum_offsets.py", "--start", "2025-11", "--gauges", str(gauges),
                                      "--out", str(out), "--cache", str(tmp_path)])
    code = 0
    try:
        bdo.main()
    except SystemExit as e:
        code = e.code
    return code, out


def test_leave_one_out_leaves_out_the_whole_site():
    # D's twin D2 stands 0.5 km away: without it, the other sites predict D
    rows = [{"id": "a", "lat": 60.0, "lon": 20.0, "offset_m": 0.30, "mean_m": 0.35},
            {"id": "b", "lat": 60.0, "lon": 20.2, "offset_m": 0.30, "mean_m": 0.35},
            {"id": "c", "lat": 60.1, "lon": 20.1, "offset_m": 0.30, "mean_m": 0.35},
            {"id": "D", "lat": 60.05, "lon": 20.1, "offset_m": 0.05, "mean_m": 0.10},
            {"id": "D2", "lat": 60.05, "lon": 20.109, "offset_m": 0.05, "mean_m": 0.10}]
    loo = {x["id"]: x for x in bdo.leave_one_out(rows)}
    assert loo["D"]["offset_loo_m"] == pytest.approx(0.30, abs=1e-6)
    assert loo["D"]["loo_m"] > vd.BIAS_MAX


def test_a_gauge_without_the_low_season_is_skipped(monkeypatch):
    edges = bdo.month_starts(datetime(2025, 11, 1, tzinfo=timezone.utc), 12)
    t = np.arange(edges[0].timestamp(), edges[-1].timestamp(), 3600.0)
    late = t >= datetime(2026, 2, 1, tzinfo=timezone.utc).timestamp()  # from February: 9 months
    model = type("M", (), {"series": lambda self, g, grid, s, e: {
        "t": t, "v": np.zeros(t.size), "lat": g["lat"], "lon": g["lon"], "km": 0.1}})()
    monkeypatch.setattr(gauge_obs, "observations", lambda g, s, e, c: (
        t[late], np.full(late.sum(), 0.1), {g["datum"]}))
    g = {"id": "X", "platform": "P", "lat": 60.0, "lon": 20.0, "datum": "BSCD2000(EH2000)"}
    row, why = bdo.gauge_row(model, None, g, edges, None)
    assert row is None and "no month 12, 01" in why
    monkeypatch.setattr(gauge_obs, "observations", lambda g, s, e, c: (t, np.full(t.size, 0.1), {g["datum"]}))
    row, why = bdo.gauge_row(model, None, g, edges, None)
    assert why is None and len(row["months"]) == 12


def test_fit_writes_the_table_when_leave_one_out_holds(tmp_path, monkeypatch):
    import json
    regions = _fit_world(monkeypatch, {"A": (60.0, 20.0, 0.10), "B": (60.0, 20.3, 0.11),
                                       "C": (60.2, 20.1, 0.10), "D": (60.1, 20.5, 0.0, "RH2000")})
    code, out = _run_fit(tmp_path, monkeypatch, regions)
    assert code == 0 and out.exists()
    doc = json.loads(out.read_text())
    assert [g["id"] for g in doc["gauges"]] == ["A", "B", "C"]
    assert doc["skipped"] == [{"id": "D", "platform": "BO_TS_TG_D",
                               "reason": "observations on ['RH2000'], not BSCD2000"}]
    assert all(g["regions"] == ["bal_a"] for g in doc["gauges"])


def test_fit_fails_without_overwriting_when_a_neighbour_overstates(tmp_path, monkeypatch):
    regions = _fit_world(monkeypatch, {"A": (60.0, 20.0, 0.30), "B": (60.0, 20.3, 0.30),
                                       "C": (60.2, 20.1, 0.30), "D": (60.1, 20.15, 0.05)})
    code, out = _run_fit(tmp_path, monkeypatch, regions)
    assert code == 2 and not out.exists()
    assert (tmp_path / "offsets.json.failed").exists()


def test_fit_fails_when_a_region_keeps_too_few_gauges(tmp_path, monkeypatch):
    regions = _fit_world(monkeypatch, {"A": (60.0, 20.0, 0.10), "B": (60.0, 20.3, 0.10)})
    code, out = _run_fit(tmp_path, monkeypatch, regions)
    assert code == 2 and not out.exists()


def test_leave_one_out_needs_another_site():
    rows = [{"id": "a", "lat": 60.0, "lon": 20.0, "offset_m": 0.1, "mean_m": 0.1},
            {"id": "b", "lat": 60.0, "lon": 20.01, "offset_m": 0.1, "mean_m": 0.1}]
    with pytest.raises(ValueError, match="no gauge of another site"):
        bdo.leave_one_out(rows)


def test_a_report_end_without_a_time_zone_is_not_validated():
    bal = MIXED["grids"][1]
    rep = {"end": "2026-12-24", "regions": {"bal_x": {"verdict": "pass", "sha256": bal["sha256"]}}}
    assert ds.is_validated(bal, rep) is False


def test_on_chart_datum_follows_the_target():
    import discover_gauges as dg
    assert dg.on_chart_datum("BSCD2000(N2000)", "bscd2000") is True
    assert dg.on_chart_datum("LAT", "bscd2000") is False
    assert dg.on_chart_datum("BSCD2000(N2000)", "lat") is False
    assert dg.on_chart_datum("Chart Datum", "lat") is True


def test_fit_fails_when_a_region_has_no_usable_gauge(tmp_path, monkeypatch):
    regions = _fit_world(monkeypatch, {"A": (60.0, 20.0, 0.10), "B": (60.0, 20.3, 0.11),
                                       "C": (60.2, 20.1, 0.10)})
    regions["bal_b"] = [{**regions["bal_a"][0], "id": "Z", "platform": "BO_TS_TG_Z", "use": False}]
    code, out = _run_fit(tmp_path, monkeypatch, regions)
    assert code == 2 and not out.exists()


def test_the_age_limits_agree():
    # both count from the offsets' window end (is_validated takes the older of it and the
    # check's window), so the catalog stops calling a pass validated when the build stops
    assert ds.SEPARATION_SOURCES["bscd2000"]["max_age_days"] == gds.OFFSETS_MAX_AGE_DAYS["cmems_bal"]


def test_committed_bscd2000_grids_are_validated_by_the_committed_report():
    import json
    rep = ds.load_validation(to_datum="bscd2000")
    end = datetime.fromisoformat(rep["end"])
    src = ds.source(validation=rep, to_datum="bscd2000")
    assert src is not None and len(src["files"]) == 10
    assert all(ds.is_validated(g, rep, now=end) for g in ds.load()["grids"] if g["to_datum"] == "bscd2000")
    assert gi.validate_source(src, src["id"]) == []
    with open(gds.offsets_table("cmems_bal")[1]) as f:
        table = json.load(f)
    assert all(x["loo_m"] <= vd.BIAS_MAX for x in table["leave_one_out"])
    assert gds.table_too_old("cmems_bal", table, now=end) is None


def test_overlapping_regions_agree_where_both_have_a_value():
    table = {"gauges": [{"lat": la, "lon": lo, "offset_m": v, "regions": ["bal_riga_estonia", "bal_stockholm_aland"]}
                        for la, lo, v in ((57.0, 18.0, 0.10), (59.5, 24.0, 0.20), (60.5, 19.0, 0.05),
                                          (56.5, 21.0, 0.15), (58.0, 23.5, 0.12))]}
    one = gds.gauge_only_grid(np.array([[58.72], [56.9]]), np.array([[20.49], [21.5]]), table, "bal_riga_estonia")
    two = gds.gauge_only_grid(np.array([[58.72], [62.0]]), np.array([[20.49], [18.0]]), table, "bal_stockholm_aland")
    assert one[0, 0] == two[0, 0]
