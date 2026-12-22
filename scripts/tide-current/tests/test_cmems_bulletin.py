# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""The CMEMS model-run lookup (cmems_bulletin) and the reference time it gives
the IBI/MED/NWS water level and the NWS currents (issue #68). No web requests:
every request is faked."""

import numpy as np
import pytest

import cmems_bulletin as cb
import grib2_writer as gw

D = lambda s: np.datetime64(s, "D")  # noqa: E731
T = lambda s: np.datetime64(s, "ms")  # noqa: E731

# Real names from the native listing of 21/22 Dec 2026.
NAMES = {
    "ibi": "CMEMS_v7r1_IBI_PHY_NRT_NL_01hav_20261222_20261222_R20261221_FC02.nc",
    "med": "20261222_2dh-CMCC--RFVL-MFSeas11-MEDATL-b20261221_fc-sv12.00.nc",
    "nws": "metoffice_foam1_amm15_NWS_SSC_b20261221_hi20261222.nc",
}


def name(family, day, b):
    d, b = day.replace("-", ""), b.replace("-", "")
    return {"ibi": f"CMEMS_v7r1_IBI_PHY_NRT_NL_01hav_{d}_{d}_R{b}_FC01.nc",
            "med": f"{d}_2dh-CMCC--ASLV-MFSeas11-MEDATL-b{b}_fc-sv12.00.nc",
            "nws": f"metoffice_foam1_amm15_NWS_SSH_b{b}_hi{d}.nc"}[family]


def listing(family, b, first, last, uploaded="2026-12-22T09:00"):
    days = np.arange(D(first), D(last) + 1)
    return {name(family, str(d), b): T(uploaded) for d in days}


# One bulletin of 22 Dec, 7 days ahead; ARCO ingested at 10:00, last step 29 Dec 00:00.
B = "2026-12-22"
STATE = (T("2026-12-22T10:00"), T("2026-12-29T00:00"))
TIMES = np.datetime64("2026-12-22T13:00", "m") + np.arange(73) * np.timedelta64(1, "h")


@pytest.mark.parametrize("family", list(NAMES))
def test_parse_real_names(family):
    assert cb.parse_name(family, NAMES[family]) == (D("2026-12-22"), D("2026-12-21"))
    assert cb.parse_name(family, "native/x/2026/12/" + NAMES[family]) == (D("2026-12-22"), D("2026-12-21"))


def test_parse_unknown_names():
    assert cb.parse_name("nws", "BAL-NEMO_PHY-2026122212.nc") is None
    assert cb.parse_name("ibi", NAMES["med"]) is None
    assert "bal" not in cb.FAMILIES


@pytest.mark.parametrize("family", list(NAMES))
def test_bulletin_found(family):
    files = listing(family, B, "2026-12-20", "2026-12-28")
    run, reason = cb.bulletin_for(family, TIMES, files, STATE, STATE)
    assert reason is None and run == np.datetime64("2026-12-22T00:00", "m")


def _check(files, before=STATE, after=STATE, times=TIMES):
    run, reason = cb.bulletin_for("nws", times, files, before, after)
    assert run is None
    return reason


def test_arco_updated_during_the_request():
    files = listing("nws", B, "2026-12-20", "2026-12-28")
    assert "updated during" in _check(files, after=(T("2026-12-22T10:30"), STATE[1]))


def test_native_has_the_new_bulletin_before_arco():
    """The owner's case: today's native files are up, the ARCO store still
    serves yesterday's. Both the upload time and the horizon say so."""
    files = listing("nws", B, "2026-12-20", "2026-12-28", uploaded="2026-12-22T09:00")
    old_arco = (T("2026-12-21T10:00"), T("2026-12-28T00:00"))
    assert "uploaded after the last ARCO ingest" in _check(files, old_arco, old_arco)
    # Upload times alone would pass (e.g. clock skew): the horizon still catches it.
    skewed = (T("2026-12-22T09:30"), T("2026-12-28T00:00"))
    assert "ARCO time axis ends" in _check(files, skewed, skewed)


def test_mixed_missing_and_duplicate_days():
    files = listing("nws", B, "2026-12-20", "2026-12-28")
    files[name("nws", "2026-12-25", "2026-12-21")] = files.pop(name("nws", "2026-12-25", B))
    assert "bulletins" in _check(files)
    files = listing("nws", B, "2026-12-20", "2026-12-28")
    del files[name("nws", "2026-12-24", B)]
    assert "0 native files for 2026-12-24" in _check(files)
    files = listing("nws", B, "2026-12-20", "2026-12-28")
    files[name("nws", "2026-12-24", "2026-12-21")] = T("2026-12-21T09:00")
    assert "2 native files for 2026-12-24" in _check(files)


def test_bulletin_after_the_first_step():
    files = listing("nws", B, "2026-12-20", "2026-12-28")
    early = np.datetime64("2026-12-21T23:00", "m") + np.arange(3) * np.timedelta64(1, "h")
    files[name("nws", "2026-12-21", B)] = T("2026-12-22T09:00")
    assert "starts after the first step" in _check(files, times=early)


def test_midnight_step_is_in_the_previous_day():
    """NWS stamps 01:00..24:00: a step at 00:00 closes the previous day's file,
    so the last step of a bulletin (29 Dec 00:00) needs no 29 Dec file."""
    files = listing("nws", B, "2026-12-22", "2026-12-28")
    t = np.array([np.datetime64("2026-12-23T00:00", "m")])
    run, reason = cb.bulletin_for("nws", t, files, STATE, STATE)
    assert reason is None
    end = np.datetime64("2026-12-26T00:00", "m") + np.arange(73) * np.timedelta64(1, "h")
    assert end[-1] == np.datetime64("2026-12-29T00:00")
    assert cb.bulletin_for("nws", end, files, STATE, STATE) == (np.datetime64("2026-12-22T00:00", "m"), None)
    del files[name("nws", "2026-12-22", B)]
    assert "0 native files for 2026-12-22" in _check(files, times=t)


def test_native_listing_follows_pages():
    calls = []

    def get(url):
        calls.append(url)
        page2 = "continuation-token" in url
        key = "native/P/D_1/2026/12/" + (NAMES["nws"] if page2 else NAMES["med"])
        trunc = "false" if page2 else "true"
        return (f'<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/">'
                f'<IsTruncated>{trunc}</IsTruncated><NextContinuationToken>tok</NextContinuationToken>'
                f'<Contents><Key>{key}</Key><LastModified>2026-12-21T09:01:13.000Z</LastModified></Contents>'
                f'</ListBucketResult>').encode()

    out = cb.native_listing("https://s3.example/mdl-native-13/native/P/D_1", D("2026-12-20"),
                            D("2026-12-31"), get=get)
    assert out == {NAMES["med"]: T("2026-12-21T09:01:13"), NAMES["nws"]: T("2026-12-21T09:01:13")}
    assert calls[0].startswith("https://s3.example/mdl-native-13?") and "native%2FP%2FD_1%2F2026%2F12%2F" in calls[0]
    assert len(calls) == 2


def test_arco_state():
    body = b'{"properties": {"admp_updated_data": "2026-12-22T09:02:30.176Z", "end_datetime": "2026-12-29T00:00:00Z"}}'
    assert cb.arco_state("u", get=lambda u: body) == (T("2026-12-22T09:02:30.176"), T("2026-12-29T00:00"))


def test_default_part_newest_released():
    def part(rel, ret=None, label=""):
        return {"label": label, "parts": [{"name": "default", "released_date": rel, "retired_date": ret,
                                           "url_metadata": f"stac/{label}",
                                           "services": [{"service_name": "original-files",
                                                         "uri": f"native/{label}"}]}]}
    desc = {"products": [{"datasets": [{"dataset_id": "x", "versions": [
        part("2025-11-25T13:00:00Z", label="202511"),
        part("2026-11-24T13:00:00Z", label="202611"),
        part("2099-01-01T00:00:00Z", label="209901"),        # not released yet
        part("2024-01-01T00:00:00Z", "2025-01-01T00:00:00Z", label="202401"),  # retired
    ]}]}]}
    got = cb.default_part("x", describe=lambda **k: desc)
    assert got == {"label": "202611", "url_metadata": "stac/202611", "native": "native/202611",
                   "updating": None}
    with pytest.raises(ValueError):
        cb.default_part("y", describe=lambda **k: desc)


def test_probe_disabled_and_errors(monkeypatch, capsys):
    p = cb.Probe("t", "x", "nws")  # ENABLED is False in every test (conftest)
    p.before()
    p.after()
    assert p.run_for(TIMES) is None and "lookup disabled" in capsys.readouterr().err
    monkeypatch.setattr(cb, "ENABLED", True)

    def boom(*a, **k):
        raise OSError("no network")
    monkeypatch.setattr(cb, "default_part", boom)
    p = cb.Probe("t", "x", "nws")
    p.before()
    p.after()
    assert p.run_for(TIMES) is None and "no network" in capsys.readouterr().err
    assert cb.Probe("t", "x", "bal").run_for(TIMES) is None


def test_probe_happy_path(monkeypatch, capsys):
    monkeypatch.setattr(cb, "ENABLED", True)
    monkeypatch.setattr(cb, "default_part", lambda d: {"label": "1", "url_metadata": "m", "native": "n"})
    monkeypatch.setattr(cb, "arco_state", lambda u: STATE)
    monkeypatch.setattr(cb, "native_listing", lambda *a: listing("nws", B, "2026-12-20", "2026-12-28"))
    p = cb.Probe("t", "x", "nws")
    p.before()
    p.after()
    assert p.run_for(TIMES) == np.datetime64("2026-12-22T00:00", "m")
    assert "model run of x: 2026-12-22T00:00 UTC" in capsys.readouterr().err


# --- run_reference ------------------------------------------------------------

def test_run_reference_hours_and_minutes():
    run = np.datetime64("2026-12-22T00:00")
    hours = np.datetime64("2026-12-22T13:00", "ns") + np.arange(3) * np.timedelta64(1, "h")
    assert gw.run_reference(hours, run) == (20261222, 0, [13, 14, 15], "h")
    means = hours + np.timedelta64(30, "m")
    assert gw.run_reference(means, run) == (20261222, 0, [810, 870, 930], "m")
    with pytest.raises(ValueError):
        gw.run_reference(hours, np.datetime64("2026-12-22T14:00"))
    with pytest.raises(ValueError):
        gw.run_reference(hours + np.timedelta64(30, "s"), run)


# --- the generators -------------------------------------------------------------

RUN = np.datetime64("2026-12-15T00:00", "m")  # the fakes' data start 06:00 / 06:30 that day


def _decode(path):
    import eccodes
    out = []
    with open(path, "rb") as f:
        while (h := eccodes.codes_grib_new_from_file(f)) is not None:
            out.append(tuple(eccodes.codes_get(h, k) for k in (
                "significanceOfReferenceTime", "dataDate", "dataTime", "indicatorOfUnitOfTimeRange",
                "forecastTime", "validityDate", "validityTime")))
            eccodes.codes_release(h)
    return out


def _fake_run(monkeypatch, run):
    monkeypatch.setattr(cb.Probe, "before", lambda self: None)
    monkeypatch.setattr(cb.Probe, "after", lambda self: None)
    monkeypatch.setattr(cb.Probe, "run_for", lambda self, times: run)


def _build(monkeypatch, tmp_path, key, run):
    """The four generators with the repo's fake subsets, the run lookup faked."""
    import test_ibi_arrays as ti
    import test_nws_med_bal_waterlevel as t3
    _fake_run(monkeypatch, run)
    out = tmp_path / ("run" if run is not None else "none")
    out.mkdir()
    if key == "ibi":
        assert ti._run(monkeypatch, out, lambda n: np.sin(np.arange(n))) == 0
    else:
        gen, region = t3._setup(monkeypatch, key, t3.FakeSubset(t3.GENS[key][1],
                                                               cur_depth=t3._currents_depth(key)))
        assert gen.process_region("t", region, str(out))[1]
    return {n: _decode(out / n) for n in ("t_currents.grb2", "t_wl_native.grb2")}


# What gets the model run (owner's decision, #68): water level of IBI, MED,
# NWS and the NWS currents. IBI/MED currents and all of BAL stay 255.
EXPECT = {"ibi": (255, 1, 0), "med": (255, 1, 0), "nws": (1, 1, 1), "bal": (255, 255, 1)}


@pytest.mark.parametrize("key", list(EXPECT))
def test_generators_section1_with_the_run(monkeypatch, tmp_path, key):
    with_run = _build(monkeypatch, tmp_path, key, RUN)
    without = _build(monkeypatch, tmp_path, key, None)
    cur_sig, wl_sig, wl_unit = EXPECT[key]
    for n, sig in (("t_currents.grb2", cur_sig), ("t_wl_native.grb2", wl_sig)):
        a, b = with_run[n], without[n]
        # Valid times identical, message for message.
        assert [m[5:] for m in a] == [m[5:] for m in b], n
        assert {m[0] for m in a} == {sig}, n
        assert {m[0] for m in b} == {255}, n
        if sig == 1:
            assert {m[1:3] for m in a} == {(20261215, 0)}, n
        else:
            assert a == b, n
    units = {m[3] for m in with_run["t_wl_native.grb2"]}
    assert units == {wl_unit}
    if key == "nws":
        assert {m[3] for m in with_run["t_currents.grb2"]} == {1}
        assert with_run["t_currents.grb2"][0][4] == 6  # 06:00, six hours after the run
    if key in ("ibi", "med"):
        assert with_run["t_wl_native.grb2"][0][4] % 60 == 30  # HH:30 in minutes


def test_waterlevel_run_is_reset_per_region(monkeypatch, tmp_path):
    """A run found for one region must not leak into the next one's water level."""
    import cmems_common as cc
    arr = {"wl_run": RUN}
    monkeypatch.setattr(cc, "subset", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("down")))
    assert cc.waterlevel_from_request("t", {}, arr, str(tmp_path), "zos",
                                      dict(dataset_id="x", variables=["zos"]), family="nws") is False
    assert arr["wl_run"] is None


def test_release_notes_say_which_files_carry_the_run(monkeypatch, capsys):
    import sys
    import currents_release_notes as crn
    for key, run_in in (("bal", None), ("ibi", "Water-level"), ("med", "Water-level"),
                        ("nws", "Currents and water-level")):
        monkeypatch.setattr(sys, "argv", ["x", key])
        crn.main()
        lines = [x for x in capsys.readouterr().out.splitlines() if "GRIB reference time" in x]
        with_run = [x for x in lines if "CMEMS model run" in x]
        if run_in is None:
            assert not with_run, key
        else:
            assert len(with_run) == 1 and with_run[0].startswith(f"- {run_in} files:"), key


# --- review follow-ups -----------------------------------------------------------

def test_half_uploaded_next_bulletin():
    """B+1 half uploaded: the requested days are already B+1, its later days
    still B. The newest day is not B+1's, so 255 even with a fresh ARCO state."""
    files = listing("nws", "2026-12-23", "2026-12-21", "2026-12-26", uploaded="2026-12-23T09:00")
    files.update(listing("nws", B, "2026-12-27", "2026-12-28"))
    fresh = (T("2026-12-23T10:00"), T("2026-12-29T00:00"))
    times = np.datetime64("2026-12-23T13:00", "m") + np.arange(25) * np.timedelta64(1, "h")
    assert "newest native day 2026-12-28 is not from bulletin 2026-12-23" in _check(files, fresh, fresh, times)


@pytest.mark.parametrize("family", ["ibi", "med"])
def test_hourly_means_horizon(family):
    """IBI/MED: HH:30 steps; ARCO stamps HH:00, so bulletin B (last day 31 Dec)
    ends 31 Dec 23:00 and the previous one 30 Dec 23:00, before 31 Dec 00:00."""
    files = listing(family, B, "2026-12-21", "2026-12-31")
    means = np.datetime64("2026-12-22T15:30", "m") + np.arange(73) * np.timedelta64(1, "h")
    now = (T("2026-12-22T10:00"), T("2026-12-31T23:00"))
    run, reason = cb.bulletin_for(family, means, files, now, now)
    assert reason is None and run == np.datetime64("2026-12-22T00:00", "m")
    old = (T("2026-12-22T10:00"), T("2026-12-30T23:00"))
    assert cb.bulletin_for(family, means, files, old, old)[0] is None


def test_native_listing_across_months():
    seen = []

    def get(url):
        seen.append(url)
        return b'<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/"><IsTruncated>false</IsTruncated></ListBucketResult>'

    cb.native_listing("https://s3.example/b/native/P/D", D("2026-12-29"), D("2027-01-10"), get=get)
    assert len(seen) == 2 and "2026%2F12%2F" in seen[0] and "2027%2F01%2F" in seen[1]


def test_native_listing_truncated_without_token():
    def get(url):
        return b'<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/"><IsTruncated>true</IsTruncated></ListBucketResult>'

    with pytest.raises(ValueError):
        cb.native_listing("https://s3.example/b/native/P/D", D("2026-12-29"), D("2026-12-30"), get=get)


def _enable(monkeypatch, states, listings):
    monkeypatch.setattr(cb, "ENABLED", True)
    monkeypatch.setattr(cb, "default_part", lambda d: {"label": "1", "url_metadata": "m", "native": "n"})
    it = iter(states)

    def state(u):
        s = next(it)
        if isinstance(s, Exception):
            raise s
        return s
    monkeypatch.setattr(cb, "arco_state", state)
    lit = iter(listings)
    monkeypatch.setattr(cb, "native_listing", lambda *a: next(lit))


def test_probe_after_fails_or_listing_fails(monkeypatch):
    _enable(monkeypatch, [STATE, OSError("stac down")], [])
    p = cb.Probe("t", "x", "nws")
    p.before()
    p.after()
    assert p.run_for(TIMES) is None
    _enable(monkeypatch, [STATE, STATE], [OSError("s3 down")])

    def boom(*a):
        raise OSError("s3 down")
    monkeypatch.setattr(cb, "native_listing", boom)
    p = cb.Probe("t", "x", "nws")
    p.before()
    p.after()
    assert p.run_for(TIMES) is None


def test_listing_is_read_again_after_an_ingest(monkeypatch):
    """Region 1 lists bulletin B; an ingest of B+1 then lands before region 2.
    Region 2 lists again (every probe does), so it sees B+1."""
    new = (T("2026-12-23T10:00"), T("2026-12-30T00:00"))
    b1 = listing("nws", "2026-12-23", "2026-12-21", "2026-12-29", uploaded="2026-12-23T09:00")
    _enable(monkeypatch, [STATE, STATE, new, new], [listing("nws", B, "2026-12-20", "2026-12-28"), b1])
    times2 = np.datetime64("2026-12-23T13:00", "m") + np.arange(25) * np.timedelta64(1, "h")
    p = cb.Probe("r1", "x", "nws")
    p.before()
    p.after()
    assert p.run_for(TIMES) == np.datetime64("2026-12-22T00:00", "m")
    p = cb.Probe("r2", "x", "nws")
    p.before()
    p.after()
    assert p.run_for(times2) == np.datetime64("2026-12-23T00:00", "m")


@pytest.mark.parametrize("key", ["ibi", "med", "nws"])
def test_generators_probe_order_and_times(monkeypatch, tmp_path, key):
    """before -> subset -> after for each probe, and run_for gets the valid
    times of the file it is for (HH:30 water level for IBI/MED)."""
    import cmems_common
    import generate_ibi_gribs
    import test_ibi_arrays as ti
    import test_nws_med_bal_waterlevel as t3
    events = []
    monkeypatch.setattr(cb.Probe, "before", lambda self: events.append(("before", self.dataset_id)))
    monkeypatch.setattr(cb.Probe, "after", lambda self: events.append(("after", self.dataset_id)))

    def run_for(self, times):
        events.append(("run_for", self.dataset_id, np.asarray(times).astype("datetime64[m]").tolist()))
        return RUN
    monkeypatch.setattr(cb.Probe, "run_for", run_for)
    if key == "ibi":
        def download(rid, r, out_dir, fh, waterlevel=True):
            events.append(("subset", "ibi"))
            return fake(rid, r, out_dir, fh, waterlevel)
        fake = ti._fake_download(lambda n: np.sin(np.arange(n)))
        monkeypatch.setattr(generate_ibi_gribs, "REGIONS", {"t": {"name": "t", "forecast_hours": 8,
                                                                  "vertical_datum": "model_native"}})
        monkeypatch.setattr(generate_ibi_gribs, "download", download)
        generate_ibi_gribs.process_region("t", generate_ibi_gribs.REGIONS["t"], str(tmp_path))
    else:
        fake = t3.FakeSubset(t3.GENS[key][1])
        gen, region = t3._setup(monkeypatch, key, fake)

        def subset(label, **k):
            events.append(("subset", k["dataset_id"]))
            return fake(label, **k)
        monkeypatch.setattr(cmems_common, "subset", subset)
        gen.process_region("t", region, str(tmp_path))
    kinds = [e[0] for e in events]
    probed = {"ibi": ["cmems_mod_ibi_phy_anfc_0.027deg-2D_PT1H-m"],
              "med": ["cmems_mod_med_phy-ssh_anfc_4.2km-2D_PT1H-m"],
              "nws": ["cmems_mod_nws_phy-cur_anfc_1.5km-2D_PT1H-i",
                      "cmems_mod_nws_phy-ssh_anfc_1.5km-2D_PT1H-i"]}[key]
    assert [e[1] for e in events if e[0] == "before"] == probed
    assert [e[1] for e in events if e[0] == "after"] == probed
    assert [e[1] for e in events if e[0] == "run_for"] == probed
    for i, k in enumerate(kinds):
        if k == "before":
            assert kinds[i + 1:i + 3] == ["subset", "after"], events
    runs = [e for e in events if e[0] == "run_for"]
    assert len(runs) == (2 if key == "nws" else 1)
    for e in runs:
        minutes = {t.minute for t in e[2]}
        assert minutes == ({0} if key == "nws" else {30}), e


def test_currents_section1_falls_back_on_a_bad_run():
    import cmems_common as cc
    arr = {"bd": 20261222, "bt": 1300, "hours": [0, 1], "ref_significance": 255,
           "times": np.array(["2026-12-22T13:00", "2026-12-22T14:00"], dtype="datetime64[ns]")}
    assert cc.currents_section1(arr, np.datetime64("2026-12-22T00:00", "m")) == (20261222, 0, [13, 14], "h", 1)
    # A run after the first step cannot be the reference time: as without a run.
    assert cc.currents_section1(arr, np.datetime64("2026-12-22T14:00", "m")) == (20261222, 1300, [0, 1], None, 255)


def test_version_change_during_the_request(monkeypatch, capsys):
    _enable(monkeypatch, [STATE, STATE], [listing("nws", B, "2026-12-20", "2026-12-28")])
    labels = iter(["202511", "202611"])
    monkeypatch.setattr(cb, "default_part",
                        lambda d: {"label": next(labels), "url_metadata": "m", "native": "n"})
    p = cb.Probe("t", "x", "nws")
    p.before()
    p.after()
    assert p.run_for(TIMES) is None
    assert "version changed during the request (202511 -> 202611)" in capsys.readouterr().err


def test_arco_update_in_progress(monkeypatch, capsys):
    _enable(monkeypatch, [STATE, STATE], [listing("nws", B, "2026-12-20", "2026-12-28")])
    monkeypatch.setattr(cb, "default_part", lambda d: {"label": "1", "url_metadata": "m", "native": "n",
                                                        "updating": "2026-12-22T09:00:00Z"})
    p = cb.Probe("t", "x", "nws")
    p.before()
    p.after()
    assert p.run_for(TIMES) is None
    assert "ARCO update in progress" in capsys.readouterr().err


def test_native_listing_is_bounded():
    """A listing that keeps paging (new or repeated tokens) gives up, so the
    lookup falls back to 255 instead of holding up the release."""
    n = {"i": 0}

    def endless(url):
        n["i"] += 1
        return (f'<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/"><IsTruncated>true</IsTruncated>'
                f'<NextContinuationToken>t{n["i"]}</NextContinuationToken></ListBucketResult>').encode()

    with pytest.raises(ValueError, match="longer than"):
        cb.native_listing("https://s3.example/b/native/P/D", D("2026-12-29"), D("2026-12-30"), get=endless)
    assert n["i"] == cb.MAX_PAGES

    def repeat(url):
        return (b'<ListBucketResult xmlns="http://s3.amazonaws.com/doc/2006-03-01/"><IsTruncated>true</IsTruncated>'
                b'<NextContinuationToken>same</NextContinuationToken></ListBucketResult>')

    with pytest.raises(ValueError, match="new continuation token"):
        cb.native_listing("https://s3.example/b/native/P/D", D("2026-12-29"), D("2026-12-30"), get=repeat)
