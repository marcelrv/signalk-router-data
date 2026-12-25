#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Which NOAA OFS regions passed the gauge validation of their chart-datum
water level (#55): one predicate for the generator (generate_ofs_gribs.py,
before it writes a `_wl_mllw` / `_wl_lwd` file) and the catalog
(catalog_waterlevel.py, `datum_validated`), so the two never disagree.

The report is datums/validation/ofs_waterlevel.json, written by
validate_ofs.py. Stdlib only (the catalog collectors run without numpy).
"""

import json
import os
from datetime import datetime, timedelta, timezone

REPORT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                           "datums", "validation", "ofs_waterlevel.json")
GREAT_LAKES = ("leofs", "lmhofs", "loofs", "lsofs")
# A pass holds this long after the end of its window; then the region is
# validated again. Besides model version and grid, the binding checks NOAA's
# datum offset (field - zeta); for the Great Lakes, whose field is zeta itself,
# that offset is 0 by construction, so a change in how NOAA puts lake levels
# on Low Water Datum would only show at the next validation.
PASS_MAX_AGE_DAYS = 365
# The catalog is rebuilt weekly, so it stops calling a region validated this
# much earlier than the generator stops writing it: one weekly build interval
# plus the 7-day client cache, with a day to spare (a missed build is not
# covered); the generator warns EXPIRY_WARNING_DAYS before a pass expires.
CATALOG_EXPIRY_MARGIN_DAYS = 15
EXPIRY_WARNING_DAYS = 30


def field_for(mid):
    """(netCDF variable, catalog vertical_datum, CO-OPS datum) of a model."""
    if mid in GREAT_LAKES:
        return "zeta", "lwd", "LWD"
    return "zetatomllw", "mllw", "MLLW"


def load_report(path=REPORT_PATH):
    with open(path) as f:
        return json.load(f)


def utcnow():
    """The time a pass is checked at (the tests pin it)."""
    return datetime.now(timezone.utc)


def _utc(t):
    return t if t.tzinfo else t.replace(tzinfo=timezone.utc)


def _window_end(report):
    try:
        return _utc(datetime.fromisoformat(report["end"]))
    except (KeyError, TypeError, ValueError):
        return None


def expires(report):
    """When the passes of `report` expire (UTC), or None for a malformed one."""
    end = _window_end(report) if isinstance(report, dict) else None
    return None if end is None else end + timedelta(days=PASS_MAX_AGE_DAYS)


def passed(mid, report, now=None, margin_days=0):
    """The report entry of a region that passed, with its binding held, on
    its validated field and datum, not older than PASS_MAX_AGE_DAYS (minus
    margin_days: the catalog stops earlier); else None. Never raises on a
    malformed report (that is no pass)."""
    if not isinstance(report, dict) or not isinstance(report.get("regions"), dict):
        return None
    r = report["regions"].get(mid)
    if not isinstance(r, dict) or r.get("verdict") != "pass" or r.get("binding") != "ok":
        return None
    var, vdatum, _ = field_for(mid)
    if r.get("field") != var or r.get("vertical_datum") != vdatum:
        return None
    if r.get("datum_method") != "provider_field" or not isinstance(r.get("model_version"), str):
        return None
    if not isinstance(r.get("datum_offset"), dict):
        return None
    end = _window_end(report)
    now = _utc(now or utcnow())
    # A window that ends in the future is malformed: no pass, never a lasting one.
    if (end is None or end > now + timedelta(days=1)
            or now - end > timedelta(days=PASS_MAX_AGE_DAYS - margin_days)):
        return None
    return r
