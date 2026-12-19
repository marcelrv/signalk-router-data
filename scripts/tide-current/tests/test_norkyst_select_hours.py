# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""Offline tests for generate_norkyst_gribs.select_hours (issue #43)."""

from datetime import datetime, timedelta, timezone

import numpy as np
import pytest

import generate_norkyst_gribs as gen

SEC_UNITS = "seconds since 1970-01-01 00:00:00"


class _Var:
    def __init__(self, values, units=SEC_UNITS):
        self._values = np.ma.array(values, dtype=np.float64)
        self.units = units

    def __getitem__(self, idx):
        return self._values[idx]


def _epoch_s(dt: datetime) -> float:
    return (dt - gen.EPOCH).total_seconds()


def _make_ds(ref_dt: datetime, start_dt: datetime, n_hours: int) -> dict:
    t0 = _epoch_s(start_dt)
    times = t0 + 3600.0 * np.arange(n_hours)
    return {
        "forecast_reference_time": _Var([_epoch_s(ref_dt)]),
        "time": _Var(times),
    }


def test_select_hours_exact_00z(capsys):
    run_dt = datetime(2026, 12, 19, 0, 0, tzinfo=timezone.utc)
    # Best-estimate axis includes prior analysis hours plus +120 h forecast.
    ds = _make_ds(run_dt, run_dt - timedelta(hours=48), 48 + 121)
    run, slots = gen.select_hours(ds, 72, 72)
    assert run == run_dt
    assert len(slots) == 73
    assert slots[0] == (48, 0)
    assert slots[-1] == (48 + 72, 72)
    assert "snapped" not in capsys.readouterr().err


@pytest.mark.parametrize("ref_dt", [
    datetime(2026, 12, 17, 23, 53, 36, tzinfo=timezone.utc),  # Dec 14 pattern (-6m24s)
    datetime(2026, 12, 17, 23, 28, 0, tzinfo=timezone.utc),   # Dec 18 pattern (-32m)
    datetime(2026, 12, 17, 23, 0, 0, tzinfo=timezone.utc),    # exact 23:00Z drift
    datetime(2026, 12, 17, 22, 58, 8, tzinfo=timezone.utc),   # Dec 12 pattern (-1h01m52s)
    datetime(2026, 12, 18, 0, 15, 0, tzinfo=timezone.utc),    # slight positive drift
])
def test_select_hours_snaps_drifted_ref_to_00z(ref_dt, capsys):
    expected_run = datetime(2026, 12, 18, 0, 0, tzinfo=timezone.utc)
    ds = _make_ds(ref_dt, expected_run - timedelta(hours=24), 24 + 121)
    run, slots = gen.select_hours(ds, 72, 72)
    assert run == expected_run
    assert len(slots) == 73
    assert slots[0] == (24, 0)
    assert slots[-1] == (24 + 72, 72)
    err = capsys.readouterr().err
    assert "snapped to 2026-12-18 00Z" in err


def test_select_hours_snaps_sub_ms_offset_silently(capsys):
    expected_run = datetime(2026, 12, 18, 0, 0, tzinfo=timezone.utc)
    ref_dt = expected_run - timedelta(microseconds=500)
    ds = _make_ds(ref_dt, expected_run - timedelta(hours=24), 24 + 73)
    run, slots = gen.select_hours(ds, 72, 72)
    assert run == expected_run
    assert len(slots) == 73
    assert slots[0] == (24, 0)
    assert "snapped" not in capsys.readouterr().err


def test_select_hours_does_not_snap_12z(capsys):
    run_dt = datetime(2026, 12, 19, 12, 0, tzinfo=timezone.utc)
    ds = _make_ds(run_dt, run_dt - timedelta(hours=12), 12 + 73)
    run, slots = gen.select_hours(ds, 72, 72)
    assert run == run_dt
    assert len(slots) == 73
    assert slots[0] == (12, 0)
    assert "snapped" not in capsys.readouterr().err


def test_select_hours_refuses_incomplete_forecast():
    run_dt = datetime(2026, 12, 19, 0, 0, tzinfo=timezone.utc)
    # Only +47 h available (e.g. FC_0001 only), need +72 h.
    ds = _make_ds(run_dt, run_dt - timedelta(hours=24), 24 + 48)
    with pytest.raises(RuntimeError, match=r"only reaches \+47 h \(need \+72 h\)"):
        gen.select_hours(ds, 72, 72)


def test_select_hours_refuses_missing_ref():
    ds = {
        "forecast_reference_time": _Var([np.nan]),
        "time": _Var([0.0, 3600.0]),
    }
    with pytest.raises(RuntimeError, match="forecast_reference_time is missing"):
        gen.select_hours(ds, 1, 1)
