#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Gauge check of the datum separation grids (#56, gate of #28 E): the LAT
grids, or with --to-datum bscd2000 the Baltic grids to BSCD2000 (#52).

For each region in datum_separation.json and each of its gauges in
gauges.json: the model water level at the gauge's cell over the past
WINDOW_DAYS days, plus the region's separation value at that cell, is
compared with the gauge's observations on its chart datum. Run by hand when a
grid is added or changed, or a model version changes; no schedule.

Model water level:
  - CMEMS (IBI, MED, NWS): the dataset's public ARCO store (geoChunked zarr, no
    login). Hourly means (IBI, MED) are stamped at the middle of their hour. This is a best-estimate series (analysis, then the newest
    forecast), so the check is of the +0 h level, which is what the datum gate
    is about; forecast skill at longer leads is not measured here.
  - NOAA STOFS: every 6-hourly run of the window, leads +0..+5 h, read from
    the run's fields.cwl.nc by range requests and interpolated on the
    model's triangles onto the cell, as generate_stofs_gribs.py does.
  - RWS DCSM-FM: Matroos keeps only about a week of runs, so the level comes
    from a local matroos-collector archive (--dcsm-archive): per UTC day the
    00Z run, leads 0-23 h, hourly, on the model's own (ZUNO) cells. So the
    check covers leads 0-23 h, not only +0..+6 h. The cell is the nearest
    native cell whose tide is that of open water (temporal std at least
    DCSM_TIDAL_SHARE of the largest among the valid cells around the gauge):
    a dry flat or a harbour basin keeps a damped "pond" level, and the gauge
    stands at the channel; cells whose mean is far from that of the cells
    around (dikes, land) are left out first. Its separation is that of the nearest node of the
    separation grid.

Cell: the separation grid's node nearest the gauge that has a separation and
a model value at >= MIN_VALID_FRACTION of the steps, within
max(MAX_KM, MAX_CELLS cells).

Per gauge (residual r = model + separation - observed; r > 0 is too much water):
  bias, median, RMSE, debiased RMSE, amplitude ratio (std model / std obs),
  best lag (shift of the observations, -90..+90 min), p95 of r outside storm
  days. Storm days: days whose mean residual is more than STORM_M from the
  median daily-mean residual (weather the model gets wrong; a datum error
  shifts every day alike), at most MAX_STORM_FRACTION of the days.
Gate per gauge (#28 E with the lower bound split by surface, 2026-12-18):
  - bias <= +BIAS_MAX;
  - bias >= -OFFICIAL_MIN_M where the surface is an official grid (france,
    denmark, netherlands, ram; too little water is the safe side), bias >=
    -(sep_surface / 3 + 0.25 m) where it
    is EOT20, which keeps a safety margin and so reads low by design (the
    floor also leaves room for a chart datum a little below LAT and a model
    mean level a little low; decided 2026-12-18 after the first run).
  A BSCD2000 grid (gauge offsets, no surface) has the official floor,
  -OFFICIAL_MIN_M.
  A gauge whose only failure is a bias below that bound, by at most
  ACCEPT_LOW_MAX_M, passes "on the safe side" when gauges.json gives it a
  sourced `accept_low` reason (the water left out is explained, e.g. a chart
  datum below LAT); the shortfall stays in the report as a warning
  (2026-12-24).
  p95 (outside storm days) > P95_MAX is a warning, not a failure: on
  macro-tidal coasts it mostly reflects the model's tide timing, which no
  separation grid can fix (2026-12-18). The report does not assign a cause;
  see the lag and amp columns.
Region: pass when every evaluated gauge passes and at least
min(MIN_GAUGES, gauges listed) were evaluated.

Usage:
    python validate_datum.py [--regions r1,r2] [--end YYYY-MM-DD] [--days 30]
        [--out DIR] [--cache DIR] [--gauges gauges.json]
        [--manifest datum_separation.json --grid-dir DIR] [--dcsm-archive DIR]
        [--to-datum lat|bscd2000]

--manifest / --grid-dir check grids built locally (generate_datum_separation.py
--output-dir) before they are on the release.

Requires: numpy, xarray, eccodes, numcodecs (CMEMS),
h5py + scipy (STOFS), netCDF4 (In Situ gauges, DCSM archive).
"""

import argparse
import hashlib
import json
import math
import os
import sys
import traceback
import urllib.error
import urllib.request
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np

import datum_separation
import gauge_obs
import msl_lat_surface

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_GAUGES = os.path.join(HERE, "gauges.json")
DEFAULT_SURFACE = os.path.join(HERE, "..", "..", "datums", "msl-lat.gz")
USER_AGENT = gauge_obs.USER_AGENT

WINDOW_DAYS = 30
MAX_KM = 2.0
MAX_CELLS = 1.5
MIN_VALID_FRACTION = 0.9
# A gauge with matched samples for less than this share of the window's hours
# is reported but not evaluated.
MIN_COVERAGE = 0.6
# Observations further than this from the nearest model time are not matched.
MAX_GAP_S = 2 * 3600

BIAS_MAX = 0.10
OFFICIAL_MIN_M = 0.35
P95_MAX = 0.15
MARGIN_FLOOR_SCALE = 1 / 3
MARGIN_FLOOR_M = 0.25
# accept_low lowers a gauge's floor by at most this much, so a later gross
# fault at an accepted gauge (a sensor jump, a wrong grid) still fails.
ACCEPT_LOW_MAX_M = 0.5
OFFICIAL_SURFACES = {"france", "denmark", "netherlands", "ram", "norway"}
STORM_M = 0.15
MAX_STORM_FRACTION = 0.2
MIN_GAUGES = 3
LAGS_MIN = range(-90, 91, 10)
# DCSM cell choice: a native cell is open water when its temporal std is at
# least this share of the largest std among the valid cells near the gauge.
# Without it Terschelling West took a pond cell 0.3 km away (amplitude ratio
# 0.43); with it, a cell 0.5 km away (0.96), 2026-12-24.
DCSM_TIDAL_SHARE = 0.85
# NorKyst: hours per OPeNDAP point request, and how many of the nearest nodes
# with a separation are tried before the gauge has "no cell".
NORKYST_HOURS_PER_REQUEST = 744
NORKYST_MAX_NODES = 5
# ... after dropping cells whose mean level is further than this from the
# median of the valid cells around the gauge: dike and land cells report a
# stagnant 3-9 m (Bath, Harlingen, Den Helder, 2026-12-24).
DCSM_MAX_MEAN_OFF_M = 0.5

STAC = "https://stac.marine.copernicus.eu/metadata"


# ---------------------------------------------------------------------------
# Scoring (pure numpy, unit tested)
# ---------------------------------------------------------------------------

def match(tm, vm, to, vo, max_gap_s=MAX_GAP_S):
    """Observations linearly interpolated to the model times; model times
    whose neighbouring observations are more than max_gap_s apart, or
    outside the observations, are dropped. Returns (t, model, obs)."""
    tm, vm = np.asarray(tm, float), np.asarray(vm, float)
    to, vo = np.asarray(to, float), np.asarray(vo, float)
    ok = np.isfinite(vm)
    tm, vm = tm[ok], vm[ok]
    if to.size < 2 or tm.size == 0:
        return np.array([]), np.array([]), np.array([])
    i = np.searchsorted(to, tm)
    inside = (i > 0) & (i < to.size)
    i = np.clip(i, 1, to.size - 1)
    gap_ok = (to[i] - to[i - 1]) <= max_gap_s
    exact = np.isin(tm, to)
    keep = (inside & gap_ok) | exact
    return tm[keep], vm[keep], np.interp(tm[keep], to, vo)


def best_lag(t, vm, to, vo, lags_min=LAGS_MIN):
    """Shift s (minutes) minimising the debiased RMSE of model(t) against
    obs(t + s): positive = the model is early."""
    best, best_s = None, 0
    for s in lags_min:
        o = np.interp(t + 60 * s, to, vo)
        e = float(np.std(vm - o))
        if best is None or e < best - 1e-12:
            best, best_s = e, s
    return best_s


def storm_days(t, r, limit=STORM_M, max_fraction=MAX_STORM_FRACTION):
    """UTC days whose mean residual is more than `limit` from the median of
    the daily-mean residuals: weather the model gets wrong (surge, set-down).
    A wrong datum shifts every day alike, so it never makes a storm day. At
    most max_fraction of the days, the furthest first."""
    day = np.floor(t / 86400).astype(np.int64)
    days = np.unique(day)
    if days.size < 3:
        return set()
    means = np.array([r[day == d].mean() for d in days])
    off = np.abs(means - np.median(means))
    order = np.argsort(-off, kind="stable")[:int(max_fraction * days.size)]
    return {int(days[k]) for k in order if off[k] > limit}


def lower_bound(surface_name, sep_surface):
    """Lowest acceptable mean bias at a gauge whose separation comes from
    `surface_name` (the msl-lat.gz grid) with MSL-LAT = sep_surface."""
    if surface_name in OFFICIAL_SURFACES:
        return -OFFICIAL_MIN_M
    return -(MARGIN_FLOOR_SCALE * abs(sep_surface) + MARGIN_FLOOR_M)


def score(tm, vm, to, vo, window_hours, surface_name, sep_surface, min_bias=None):
    """Metrics and verdict of one gauge. vm: model + separation (chart datum),
    vo: observations on chart datum. window_hours: the number of model
    samples a complete window has (hours for hourly models). min_bias: a
    fixed lower bound instead of lower_bound() (a provider's own chart-datum
    field has no MSL-LAT surface); sep_surface is then None."""
    t, m, o = match(tm, vm, to, vo)
    out = {"n": int(t.size), "coverage": round(t.size / window_hours, 3) if window_hours else 0.0,
           "surface": surface_name}
    if sep_surface is not None:
        out["sep_surface_m"] = round(float(sep_surface), 3)
    if t.size < 24:
        out.update(verdict="no data", reasons=[f"{t.size} matched samples"])
        return out
    r = m - o
    storms = storm_days(t, r)
    calm = ~np.isin(np.floor(t / 86400).astype(np.int64), list(storms)) if storms else np.ones(t.size, bool)
    p95_calm = float(np.percentile(r[calm], 95)) if calm.sum() >= 24 else float("nan")
    out.update({
        "bias_m": round(float(r.mean()), 3),
        "median_m": round(float(np.median(r)), 3),
        "rmse_m": round(float(np.sqrt((r ** 2).mean())), 3),
        "drmse_m": round(float(r.std()), 3),
        "amp_ratio": round(float(m.std() / o.std()), 3) if o.std() > 0 else None,
        "lag_min": best_lag(t, m, to, vo),
        "p95_m": round(float(np.percentile(r, 95)), 3),
        "p95_calm_m": round(p95_calm, 3),
        "storm_days": len(storms),
        "min_bias_m": round(lower_bound(surface_name, sep_surface) if min_bias is None else min_bias, 3),
    })
    reasons, warnings = [], []
    if out["coverage"] < MIN_COVERAGE:
        out.update(verdict="no data", reasons=[f"coverage {out['coverage']:.0%} < {MIN_COVERAGE:.0%}"])
        return out
    if out["bias_m"] > BIAS_MAX:
        reasons.append(f"bias {out['bias_m']:+.2f} m > +{BIAS_MAX:.2f} (too much water)")
    if not (p95_calm <= P95_MAX):
        warnings.append(f"p95 {out['p95_calm_m']:+.2f} m > +{P95_MAX:.2f}")
    if out["bias_m"] < out["min_bias_m"]:
        reasons.append(f"bias {out['bias_m']:+.2f} m < {out['min_bias_m']:+.2f}")
        out["below_floor"] = True
    out.update(verdict="fail" if reasons else "pass", reasons=reasons, warnings=warnings)
    return out


def accept_low(row, reason, max_m=ACCEPT_LOW_MAX_M):
    """A gauge whose only failure is a bias below the lower bound, by at most
    ACCEPT_LOW_MAX_M, passes on the safe side when gauges.json gives a
    sourced reason (`accept_low`): the water left out is explained. The
    shortfall stays in the report as a warning. Too much water, any other
    failure and a bias further down still fail. max_m (gauges.json
    `accept_low_max_m`): a smaller cap for this gauge, the shortfall its
    reason explains."""
    if not reason or row.get("verdict") != "fail" or not row.get("below_floor") or len(row["reasons"]) != 1:
        return row
    # Fail closed: a broken cap (not a finite positive number up to the global
    # ACCEPT_LOW_MAX_M) is no cap, and the gauge keeps its fail (an error row
    # would not count against the region). Callers pass
    # gauge.get("accept_low_max_m", ACCEPT_LOW_MAX_M): an explicit null is
    # broken too. An int is compared, never converted to float (it may overflow).
    ok = (isinstance(max_m, (int, float)) and not isinstance(max_m, bool)
          and (isinstance(max_m, int) or math.isfinite(max_m)) and 0 < max_m <= ACCEPT_LOW_MAX_M)
    if not ok:
        return {**row, "reasons": row["reasons"] + [
            f"accept_low_max_m {max_m!r} is not a positive number up to {ACCEPT_LOW_MAX_M} m"]}
    cap = float(max_m)
    # The shortfall is reported in mm: compare it rounded with the cap as
    # configured, so exactly the cap passes and a finer cap is not rounded up.
    if round(row["bias_m"] - row["min_bias_m"], 3) < -cap:
        return {**row, "reasons": row["reasons"] + [f"more than {cap:.3f} m below the floor: "
                                                    f"accept_low ({reason}) does not cover it"]}
    low = row["reasons"][0]
    return {**row, "verdict": "pass", "reasons": [], "accepted_low": reason,
            "warnings": row.get("warnings", []) + [f"safe side, {low}, accepted: {reason}"]}


def datum_mismatch(gauge, datums):
    """Reason when the observations name a datum other than the gauge's
    configured one (an upstream datum change), else None."""
    want = (gauge.get("datum") or "").strip().lower()
    seen = {d.strip().lower() for d in datums if d}
    if not want or not seen or seen == {want}:
        return None
    return f"observations on {sorted(datums)}, gauges.json says '{gauge['datum']}'"


def region_verdict(results, listed):
    """pass / fail / no data for a region from its gauges' results."""
    evaluated = [r for r in results if r.get("verdict") in ("pass", "fail")]
    need = min(MIN_GAUGES, listed)
    if not evaluated:
        return "no data"
    if any(r["verdict"] == "fail" for r in evaluated):
        return "fail"
    if len(evaluated) < need:
        return f"too few gauges ({len(evaluated)} of {need})"
    return "pass"


# ---------------------------------------------------------------------------
# Separation grid
# ---------------------------------------------------------------------------

def _download(url, path):
    if os.path.exists(path):
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=300) as resp, open(path + ".part", "wb") as f:
        f.write(resp.read())
    os.replace(path + ".part", path)
    return path


def read_separation(path):
    """(lats 1-D, lons 1-D, values (nj, ni) with NaN) of a separation grid."""
    import eccodes
    with open(path, "rb") as f:
        gid = eccodes.codes_grib_new_from_file(f)
        try:
            g = lambda k: eccodes.codes_get(gid, k)  # noqa: E731
            ni, nj = g("Ni"), g("Nj")
            lat0, lon0 = g("latitudeOfFirstGridPointInDegrees"), g("longitudeOfFirstGridPointInDegrees")
            dj, di = g("jDirectionIncrementInDegrees"), g("iDirectionIncrementInDegrees")
            if g("jScansPositively") != 1:
                raise ValueError(f"{path}: expected rows south to north")
            v = eccodes.codes_get_values(gid).astype(np.float64)
            if g("bitmapPresent"):
                v[v == g("missingValue")] = np.nan
        finally:
            eccodes.codes_release(gid)
    lon0 = lon0 - 360 if lon0 > 180 else lon0
    return lat0 + dj * np.arange(nj), lon0 + di * np.arange(ni), v.reshape(nj, ni)


def km(lat1, lon1, lat2, lon2):
    return np.hypot((lat2 - lat1) * 111.2, (lon2 - lon1) * 111.2 * np.cos(np.radians(lat1)))


def max_km(lats, lons, gauge=None):
    """Search radius for a gauge's cell. gauges.json can widen it per gauge
    (`max_km`, e.g. a gauge up a loch the grid does not reach), never narrow
    it: a smaller radius could turn a failing gauge into "no cell"."""
    dlat = abs(lats[1] - lats[0]) * 111.2
    dlon = abs(lons[1] - lons[0]) * 111.2 * math.cos(math.radians(float(np.mean(lats))))
    radius = max(MAX_KM, MAX_CELLS * math.hypot(dlat, dlon))
    if gauge and gauge.get("max_km"):
        radius = max(radius, float(gauge["max_km"]))
    return radius


# ---------------------------------------------------------------------------
# Model water level
# ---------------------------------------------------------------------------

def arco_url(source_id):
    """geoChunked zarr of the source's water-level dataset, at the version the
    separation grids were made for (CMEMS_MDT, CMEMS_MEAN or CMEMS_WL pins)."""
    import generate_datum_separation as gds
    m = gds.cmems_pin(source_id)
    url = f"{STAC}/{m['product']}/{m['water_level']}_{m['version']}/dataset.stac.json"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.load(resp)["assets"]["geoChunked"]["href"]


_UNIT_S = {"seconds": 1, "minutes": 60, "hours": 3600, "days": 86400}


def cf_seconds(values, units):
    """CF time values ('<unit> since <date>[ time][ zone]') -> unix seconds."""
    unit, _, ref = units.partition(" since ")
    if unit not in _UNIT_S or not ref:
        raise ValueError(f"unexpected time units {units!r}")
    ref = ref.strip().replace("T", " ")
    day, _, clock = ref.partition(" ")
    clock = clock.split("+")[0].rstrip("Z").strip() or "00:00:00"
    base = datetime.strptime(f"{day} {clock[:8]}", "%Y-%m-%d %H:%M:%S" if clock.count(":") == 2
                             else "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc).timestamp()
    return base + np.asarray(values, dtype=np.float64) * _UNIT_S[unit]


def centre_means(times, dataset_id):
    """Time stamps of hourly-mean datasets (`..._PT1H-m`) moved to the middle of
    their hour. The native files stamp a mean at HH:30, the ARCO stores (and so
    copernicusmarine.subset) at HH:00, the start of the hour (IBI checked
    2026-12-18, MED 2026-12-25); a stamp already at HH:30 is left alone."""
    times = np.asarray(times, dtype=np.float64)
    if dataset_id.endswith("-m") and times.size and np.all(np.mod(times, 3600) == 0):
        return times + 1800
    return times


class Cmems:
    """Point time series from a CMEMS ARCO zarr (v2) store over plain HTTP.

    Only numpy and numcodecs: a chunk the store does not have (all land)
    answers 403 or 404 and reads as missing."""
    VARIABLE = "zos"

    def __init__(self, source_id):
        import generate_datum_separation as gds
        pin = gds.cmems_pin(source_id)
        self.dataset_id = pin["water_level"]
        self.VARIABLE = pin.get("variable", self.VARIABLE)  # zos, or BAL's sla
        self.url = arco_url(source_id)
        self.meta = json.loads(self._get(".zmetadata"))["metadata"]
        self.lat = self._whole("latitude").astype(np.float64)
        self.lon = self._whole("longitude").astype(np.float64)
        self.time = centre_means(cf_seconds(self._whole("time"), self.meta["time/.zattrs"]["units"]),
                                 self.dataset_id)

    def _get(self, key):
        req = urllib.request.Request(f"{self.url}/{key}", headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                return resp.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
            raise

    def _chunk(self, var, idx):
        import numcodecs
        za = self.meta[f"{var}/.zarray"]
        shape = [min(c, s - i * c) for c, s, i in zip(za["chunks"], za["shape"], idx)]
        raw = self._get(f"{var}/" + ".".join(str(i) for i in idx))
        if raw is None:
            return None
        if za.get("filters"):
            raise ValueError(f"{var}: zarr filters not supported")
        data = numcodecs.get_codec(za["compressor"]).decode(raw) if za["compressor"] else raw
        # Edge chunks are stored at full chunk size.
        a = np.frombuffer(data, dtype=za["dtype"]).reshape(za["chunks"])
        return a[tuple(slice(0, n) for n in shape)]

    def _whole(self, var):
        za = self.meta[f"{var}/.zarray"]
        n = -(-za["shape"][0] // za["chunks"][0])
        return np.concatenate([self._chunk(var, (k,)) for k in range(n)])

    def box(self, lat, lon, start, end, half_deg=0.1):
        """(t seconds, lats, lons, values (t, nj, ni)) around a point."""
        za = self.meta[f"{self.VARIABLE}/.zarray"]
        at = self.meta[f"{self.VARIABLE}/.zattrs"]
        ct, cj, ci = za["chunks"]
        jl = np.nonzero(np.abs(self.lat - lat) <= half_deg)[0]
        il = np.nonzero(np.abs(self.lon - lon) <= half_deg)[0]
        tl = np.nonzero((self.time >= start.timestamp()) & (self.time < end.timestamp()))[0]
        if jl.size == 0 or il.size == 0 or tl.size == 0:
            return None
        j0, j1, i0, i1, t0, t1 = jl[0], jl[-1] + 1, il[0], il[-1] + 1, tl[0], tl[-1] + 1
        out = np.full((t1 - t0, j1 - j0, i1 - i0), np.nan)
        for kt in range(t0 // ct, (t1 - 1) // ct + 1):
            for kj in range(j0 // cj, (j1 - 1) // cj + 1):
                for ki in range(i0 // ci, (i1 - 1) // ci + 1):
                    c = self._chunk(self.VARIABLE, (kt, kj, ki))
                    if c is None:
                        continue
                    c = c.astype(np.float64)
                    c[c == za["fill_value"]] = np.nan
                    if "missing_value" in at:
                        c[c == at["missing_value"]] = np.nan
                    c = c * at.get("scale_factor", 1.0) + at.get("add_offset", 0.0)
                    # Overlap of this chunk with the wanted box, in both frames.
                    ts, js, is_ = kt * ct, kj * cj, ki * ci
                    a0, a1 = max(t0, ts), min(t1, ts + c.shape[0])
                    b0, b1 = max(j0, js), min(j1, js + c.shape[1])
                    d0, d1 = max(i0, is_), min(i1, is_ + c.shape[2])
                    out[a0 - t0:a1 - t0, b0 - j0:b1 - j0, d0 - i0:d1 - i0] = \
                        c[a0 - ts:a1 - ts, b0 - js:b1 - js, d0 - is_:d1 - is_]
        return self.time[t0:t1], self.lat[j0:j1], self.lon[i0:i1], out

    def series(self, gauge, sep, start, end):
        lats, lons, values = sep
        # The box must hold every cell within the search radius (in longitude
        # degrees, which shrink with latitude); 0.1 deg covers the default.
        radius = max_km(lats, lons, gauge)
        half_deg = max(0.1, 1.1 * radius / (111.2 * math.cos(math.radians(gauge["lat"]))))
        got = self.box(gauge["lat"], gauge["lon"], start, end, half_deg=half_deg)
        if got is None:
            return None
        t, la, lo, z = got
        frac = np.isfinite(z).mean(axis=0) if t.size else np.zeros((la.size, lo.size))
        LA, LO = np.meshgrid(la, lo, indexing="ij")
        # Separation at each model node: the separation grid is on the water-level
        # file's grid, a subset of the model grid, so the nearest node is the same
        # node (checked to be within a tenth of a cell).
        j = np.clip(np.rint((LA - lats[0]) / (lats[1] - lats[0])).astype(int), 0, lats.size - 1)
        i = np.clip(np.rint((LO - lons[0]) / (lons[1] - lons[0])).astype(int), 0, lons.size - 1)
        same = (np.abs(lats[j] - LA) < 0.1 * abs(lats[1] - lats[0])) & \
               (np.abs(lons[i] - LO) < 0.1 * abs(lons[1] - lons[0]))
        s = np.where(same, values[j, i], np.nan)
        d = km(gauge["lat"], gauge["lon"], LA, LO)
        ok = (frac >= MIN_VALID_FRACTION) & np.isfinite(s) & (d <= max_km(lats, lons, gauge))
        if not ok.any():
            return None
        jj, ii = np.unravel_index(np.argmin(np.where(ok, d, np.inf)), d.shape)
        return {"t": t, "v": z[:, jj, ii], "sep": float(s[jj, ii]), "lat": float(LA[jj, ii]),
                "lon": float(LO[jj, ii]), "km": float(d[jj, ii])}


class Stofs:
    """Leads +0..+5 h of every run in the window at one target cell."""

    LEADS = 6

    def __init__(self, region, cache_dir):
        import generate_stofs_gribs as g
        self.g, self.region, self.cache_dir = g, region, cache_dir
        self.mesh = None
        # Run -> opened cwl metadata (or None when the run is missing), shared
        # by the region's gauges: opening a run's HDF5 index is the slow part.
        self.cwl = {}

    def _cwl(self, run):
        if run not in self.cwl:
            try:
                self.cwl[run] = self.g.open_cwl(self.g.run_urls(run)["cwl"], run)
            except Exception as e:  # a missing or late run only thins the series
                print(f"    STOFS {run:%Y%m%d%H}: {type(e).__name__}: {e}", file=sys.stderr)
                self.cwl[run] = None
        return self.cwl[run]

    def close(self):
        for c in self.cwl.values():
            if c is not None:
                c["h5"].close()
                c["file"].close()
        self.cwl = {}

    def _mesh(self, run):
        g = self.g
        urls = g.run_urls(run)
        hdr = g.parse_cdf_header(g._get_range(urls["vel"], 0, g.HEADER_BYTES))
        rid, r = self.region
        return g.load_mesh(urls["vel"], hdr, rid, r["bounds"],
                           os.path.join(self.cache_dir, "stofs_mesh") if self.cache_dir else None)

    def _first_mesh(self, runs):
        """Mesh of the latest run that has one (the mesh is the same in all)."""
        for run in reversed(runs):
            try:
                return self._mesh(run)
            except Exception as e:
                print(f"    STOFS mesh {run:%Y%m%d%H}: {type(e).__name__}: {e}", file=sys.stderr)
        raise RuntimeError("no STOFS run in the window has a mesh")

    def series(self, gauge, sep, start, end):
        g = self.g
        lats, lons, values = sep
        d = km(gauge["lat"], gauge["lon"], *np.meshgrid(lats, lons, indexing="ij"))
        ok = np.isfinite(values) & (d <= max_km(lats, lons, gauge))
        if not ok.any():
            return None
        runs = []
        run = start.replace(hour=start.hour // 6 * 6, minute=0, second=0, microsecond=0)
        while run < end:
            runs.append(run)
            run += timedelta(hours=6)
        if self.mesh is None:
            self.mesh = self._first_mesh(runs)
        mesh = self.mesh
        res = abs(lats[1] - lats[0])
        # Nearest separation node whose cell the mesh covers (same rule as the
        # generator: inside a triangle, or a node within half a cell diagonal).
        order = np.argsort(np.where(ok, d, np.inf), axis=None)
        row = None
        for flat in order[:25]:
            jj, ii = np.unravel_index(flat, d.shape)
            if not ok[jj, ii]:
                break
            mat, valid, _ = g.build_interpolator(mesh, np.array([lats[jj], lats[jj] + res]),
                                                 np.array([lons[ii], lons[ii] + res]))
            if valid[0, 0]:
                row = mat.getrow(0)
                break
        if row is None:
            return None
        cols = row.indices
        nodes = mesh["nodes"][cols]
        order_n = np.argsort(nodes)
        nodes_s, w = nodes[order_n], row.data[order_n]
        ranges = g.node_ranges(nodes_s)
        ts, vs = [], []
        for run in runs:
            url = g.run_urls(run)["cwl"]
            cwl = self._cwl(run)
            if cwl is None:
                continue
            slots = g.select_hours(cwl["leads"], self.LEADS - 1, self.LEADS - 1)
            pieces = [g.zeta_jobs(url, cwl, ti, ranges) for ti, _ in slots]
            data = g.fetch_all([j for per in pieces for p in per for j in p])
            pos = 0
            for (ti, lead), per in zip(slots, pieces):
                chunks = []
                for p in per:
                    chunks.append(np.frombuffer(b"".join(data[pos:pos + len(p)]), "<f4"))
                    pos += len(p)
                z = g.gather(chunks, ranges, nodes_s).astype(np.float64)
                ts.append((run + timedelta(hours=lead)).timestamp())
                vs.append(np.nan if (z <= g.DRY + 1).any() else float(z @ w))
        ts, vs = np.array(ts), np.array(vs)
        # Later leads of the last runs reach past the window: [start, end).
        sel = (ts >= start.timestamp()) & (ts < end.timestamp())
        ts, vs = ts[sel], vs[sel]
        return {"t": ts, "v": vs, "sep": float(values[jj, ii]),
                "lat": float(lats[jj]), "lon": float(lons[ii]), "km": float(d[jj, ii])}


class Dcsm:
    """Point series of DCSM-FM `sep` from a matroos-collector archive:
    <archive>/grid.nc (lat, lon of the ZUNO cells) and
    <archive>/YYYY/dcsm100m_nl_YYYYMMDD.nc (time in minutes since the epoch,
    sep int16 mm, dry = fill), one file per UTC day."""

    def __init__(self, archive):
        import netCDF4
        if not archive:
            raise ValueError("DCSM needs --dcsm-archive (a matroos-collector data directory)")
        self.archive = archive
        with netCDF4.Dataset(os.path.join(archive, "grid.nc")) as g:
            self.lat = np.ma.filled(g["lat"][:], np.nan).astype(np.float64)
            self.lon = np.ma.filled(g["lon"][:], np.nan).astype(np.float64)

    def _files(self, start, end):
        out, day = [], start.replace(hour=0, minute=0, second=0, microsecond=0)
        while day < end:
            f = os.path.join(self.archive, f"{day:%Y}", f"dcsm100m_nl_{day:%Y%m%d}.nc")
            if os.path.exists(f):
                out.append(f)
            day += timedelta(days=1)
        return out

    def series(self, gauge, sep, start, end):
        import netCDF4
        lats, lons, values = sep
        d = km(gauge["lat"], gauge["lon"], self.lat, self.lon)
        rows, cols = np.nonzero(np.isfinite(d) & (d <= max_km(lats, lons, gauge)))
        if rows.size == 0:
            return None
        r0, r1, c0, c1 = rows.min(), rows.max() + 1, cols.min(), cols.max() + 1
        ts, zs = [], []
        for f in self._files(start, end):
            with netCDF4.Dataset(f) as ds:
                t = np.asarray(ds["time"][:], dtype=np.float64) * 60.0
                z = np.ma.filled(ds["sep"][:, r0:r1, c0:c1].astype(np.float64), np.nan)
            ts.append(t)
            zs.append(z[:, rows - r0, cols - c0])
        if not ts:
            return None
        t, z = np.concatenate(ts), np.concatenate(zs)
        sel = (t >= start.timestamp()) & (t < end.timestamp())
        t, z = t[sel], z[sel]
        if t.size == 0:
            return None
        # Separation at the nearest node of the separation grid, within half a cell.
        cl, co = self.lat[rows, cols], self.lon[rows, cols]
        j = np.clip(np.rint((cl - lats[0]) / (lats[1] - lats[0])).astype(int), 0, lats.size - 1)
        i = np.clip(np.rint((co - lons[0]) / (lons[1] - lons[0])).astype(int), 0, lons.size - 1)
        near = (np.abs(lats[j] - cl) <= 0.5 * abs(lats[1] - lats[0])) & \
               (np.abs(lons[i] - co) <= 0.5 * abs(lons[1] - lons[0]))
        s = np.where(near, values[j, i], np.nan)
        valid = np.isfinite(z).mean(axis=0) >= MIN_VALID_FRACTION
        if not valid.any():
            return None
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            mean, std = np.nanmean(z, axis=0), np.nanstd(z, axis=0)
        # Cells on dikes and land report a level metres above the water.
        valid &= np.abs(mean - np.median(mean[valid])) <= DCSM_MAX_MEAN_OFF_M
        std = np.where(valid, std, 0.0)
        ok = valid & np.isfinite(s) & (std >= DCSM_TIDAL_SHARE * std.max())
        if not ok.any():
            return None
        k = int(np.argmin(np.where(ok, d[rows, cols], np.inf)))
        return {"t": t, "v": z[:, k], "sep": float(s[k]), "lat": float(cl[k]), "lon": float(co[k]),
                "km": float(d[rows[k], cols[k]])}


# generate_norkyst_gribs.stuck_cells, judged here per block of STUCK_BLOCK_H
# hours (about one forecast run, the span the generator judges it over).
STUCK_RANGE_M = 0.01
STUCK_MIN_STEPS = 13
STUCK_BLOCK_H = 72


def stuck_hours(z):
    """bool per hour of a cell's hourly series: inside a block of STUCK_BLOCK_H
    hours (STUCK_MIN_STEPS or more) that is finite throughout and varies less
    than STUCK_RANGE_M, i.e. hours the generator leaves that cell out of."""
    out = np.zeros(z.shape, bool)
    for a in range(0, z.size, STUCK_BLOCK_H):
        c = z[a:a + STUCK_BLOCK_H]
        if c.size >= STUCK_MIN_STEPS and np.isfinite(c).all() and np.ptp(c) < STUCK_RANGE_M:
            out[a:a + STUCK_BLOCK_H] = True
    return out


class Norkyst:
    """Point series of NorKyst v3 `zeta` on a region's water-level grid, from
    the best-estimate aggregation on thredds.met.no (its time axis keeps the
    analysis hours of past runs). The region's regridder is rebuilt as
    generate_norkyst_gribs builds it, so the value at a node is the one the
    water-level file has there; only the native cells behind that node are
    read."""

    def __init__(self, rid, pinned):
        """`pinned`: model_fingerprint of the model mean the grid under test was
        made from (its manifest entry's model_mean)."""
        import netCDF4
        from generate_dcsm_gribs import build_regridder, target_axes
        from generate_norkyst_gribs import DATASET_URL, REGIONS, crop_window
        from norkyst import model_fingerprint
        r = REGIONS[rid]
        self.ds = netCDF4.Dataset(DATASET_URL)
        try:
            self.ds.set_auto_mask(True)
            # The land mask from one recent hour (zeta has the mask of u, fixed
            # in time); the fingerprint is taken at that same hour.
            k = self.ds["time"].shape[0] - 30
            # A model grid or sea mask changed in place since the mean was made
            # makes the grid wrong, whatever the check says.
            live = model_fingerprint(self.ds, k)
            if live != pinned:
                raise ValueError(f"NorKyst grid or sea mask {live[:12]} is not the one of the pinned mean "
                                 f"({pinned[:12]})")
            lat = np.ma.filled(self.ds["lat"][:], np.nan).astype(np.float64)
            lon = np.ma.filled(self.ds["lon"][:], np.nan).astype(np.float64)
            self.rs, self.cs = crop_window(lat, lon, r["bounds"])
            z0 = self.ds["zeta"][k, self.rs, self.cs]
            self.wet = ~np.ma.getmaskarray(z0)
            self.lats, self.lons = target_axes(r["bounds"], r["target_res_lat_deg"], r["target_res_lon_deg"])
            self.mat, self.valid, _ = build_regridder(lat[self.rs, self.cs], lon[self.rs, self.cs],
                                                      self.wet, self.lats, self.lons)
            self.mat = self.mat.tocsr()
            wr, wc = np.nonzero(self.wet)
            self.wet_rc = (wr + self.rs.start, wc + self.cs.start)
            self.t = np.ma.filled(self.ds["time"][:], np.nan).astype(np.float64)
        except BaseException:
            self.ds.close()
            raise

    def close(self):
        self.ds.close()

    def _cell(self, j, i, a, b):
        out = []
        for k in range(a, b, NORKYST_HOURS_PER_REQUEST):
            k1 = min(k + NORKYST_HOURS_PER_REQUEST, b)
            out.append(np.ma.filled(self.ds["zeta"][k:k1, j, i].astype(np.float64), np.nan))
        return np.concatenate(out) if out else np.zeros(0)

    def series(self, gauge, sep, start, end):
        lats, lons, values = sep
        if lats.size != self.lats.size or lons.size != self.lons.size or \
                not (np.allclose(lats, self.lats, atol=1e-6) and np.allclose(lons, self.lons, atol=1e-6)):
            raise ValueError("the separation grid is not on the region's water-level grid")
        LA, LO = np.meshgrid(lats, lons, indexing="ij")
        d = km(gauge["lat"], gauge["lon"], LA, LO)
        ok = np.isfinite(values) & (d <= max_km(lats, lons, gauge)) & self.valid
        if not ok.any():
            return None
        a = int(np.searchsorted(self.t, start.timestamp()))
        b = int(np.searchsorted(self.t, end.timestamp()))
        if b <= a:
            return None
        t = self.t[a:b]
        for flat in np.argsort(np.where(ok, d, np.inf), axis=None)[:NORKYST_MAX_NODES]:
            jj, ii = np.unravel_index(flat, d.shape)
            if not ok[jj, ii]:
                break
            row = self.mat.getrow(int(jj) * lons.size + int(ii))
            num = np.zeros(t.size)
            den = np.zeros(t.size)
            for col, w in zip(row.indices, row.data):
                if w <= 0:
                    continue
                z = self._cell(int(self.wet_rc[0][col]), int(self.wet_rc[1][col]), a, b)
                fin = np.isfinite(z) & ~stuck_hours(z)
                num += np.where(fin, z, 0.0) * w
                den += fin * w
            v = np.where(den >= 0.5, num / np.where(den > 0, den, 1.0), np.nan)
            if np.isfinite(v).mean() >= MIN_VALID_FRACTION:
                return {"t": t, "v": v, "sep": float(values[jj, ii]), "lat": float(LA[jj, ii]),
                        "lon": float(LO[jj, ii]), "km": float(d[jj, ii])}
        return None


def model_for(grid, cache_dir, dcsm_archive=None):
    src = grid["currents_source_id"]
    if src in ("cmems_bal", "cmems_ibi", "cmems_med", "cmems_nws"):
        return Cmems(src)
    if src == "noaa_stofs":
        import generate_stofs_gribs as g
        return Stofs((grid["region_id"], g.REGIONS[grid["region_id"]]), cache_dir)
    if src == "rws_dcsm":
        return Dcsm(dcsm_archive)
    if src == "norkyst":
        return Norkyst(grid["region_id"], grid["model_mean"]["model_fingerprint"])
    raise ValueError(f"no model reader for {src}")


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------

def fmt(v, f="{:+.2f}"):
    return "–" if v is None or (isinstance(v, float) and math.isnan(v)) else f.format(v)


def region_markdown(rid, verdict, rows, start, end):
    lines = [f"### {rid}: {verdict}", "",
             f"{start:%Y-%m-%d} to {end:%Y-%m-%d}; r = model + separation − observed (m), "
             "r > 0 is too much water.", "",
             "| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for g in rows:
        lines.append("| {name} | {km} | {surface} | {n} | {bias} | {minb} | {med} | {drmse} | {p95} | {sd} | {amp} | {lag} | {v} |".format(
            name=g["id"], km=fmt(g.get("km"), "{:.1f}"), surface=g.get("surface") or "–", n=g.get("n", 0),
            bias=fmt(g.get("bias_m")), minb=fmt(g.get("min_bias_m")), med=fmt(g.get("median_m")),
            drmse=fmt(g.get("drmse_m"), "{:.2f}"), p95=fmt(g.get("p95_calm_m")), sd=g.get("storm_days", "–"),
            amp=fmt(g.get("amp_ratio"), "{:.2f}"), lag=fmt(g.get("lag_min"), "{:+d}"),
            v=g["verdict"] + (": " + "; ".join(g["reasons"]) if g.get("reasons") else "")
            + ("; warning: " + "; ".join(g["warnings"]) if g.get("warnings") else "")))
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def _verify_sha256(path, expected):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    got = h.hexdigest()
    if got != expected:
        raise RuntimeError(f"{os.path.basename(path)}: sha256 {got} != expected {expected}")


def validate_region(grid, gauges, surface, start, end, cache_dir, grid_dir=None, dcsm_archive=None):
    rid = grid["region_id"]
    local = os.path.join(grid_dir, grid["filename"]) if grid_dir else None
    if local and os.path.exists(local):
        path = local
    else:
        path = _download(f"{datum_separation.RELEASE_BASE}/{grid['filename']}",
                         os.path.join(cache_dir, "sep", grid["filename"]))
    _verify_sha256(path, grid["sha256"])
    sep = read_separation(path)
    model = model_for(grid, cache_dir, dcsm_archive)
    hours = (end - start).total_seconds() / 3600
    rows = []
    for gauge in gauges:
        row = {"id": gauge["id"], "source": gauge["source"]}
        if not gauge.get("use", True):
            row.update(verdict="excluded", reasons=[gauge.get("reason", "")])
            rows.append(row)
            continue
        try:
            ms = model.series(gauge, sep, start, end)
            if ms is None:
                row.update(verdict="no cell", reasons=["no model cell with a separation nearby"])
                rows.append(row)
                continue
            to, vo, datums = gauge_obs.observations(gauge, start, end, cache_dir)
            changed = datum_mismatch(gauge, datums)
            if changed:
                row.update(verdict="fail", reasons=[changed], obs_datums=sorted(datums))
                rows.append(row)
                print(f"  {rid} {gauge['id']}: fail, {changed}", file=sys.stderr)
                continue
            if grid.get("to_datum", "lat") == "lat":
                name = msl_lat_surface.source_names(surface, ms["lat"], ms["lon"])[0]
                sep_surface = float(msl_lat_surface.separation(surface, np.array([ms["lat"]]),
                                                               np.array([ms["lon"]]))[0])
                row.update(score(ms["t"], ms["v"] + ms["sep"], to, vo, hours, name, sep_surface))
            else:  # gauge offsets alone: no surface, the official floor
                row.update(score(ms["t"], ms["v"] + ms["sep"], to, vo, hours, "gauge offsets", None,
                                 min_bias=-OFFICIAL_MIN_M))
            # accept_low_offset_m cites NOAA's offset at an OFS cell, which only
            # validate_ofs.py checks: here such a reason does not apply.
            low = None if "accept_low_offset_m" in gauge else gauge.get("accept_low")
            row = accept_low(row, low, gauge.get("accept_low_max_m", ACCEPT_LOW_MAX_M))
            if low is None and gauge.get("accept_low") and row["verdict"] == "fail" and row.get("below_floor"):
                row["reasons"] = row["reasons"] + ["accept_low not applied: accept_low_offset_m only applies to NOAA OFS"]
            row.update(km=round(ms["km"], 2), cell=[round(ms["lat"], 5), round(ms["lon"], 5)],
                       separation_m=round(ms["sep"], 3), obs_datums=sorted(datums))
        except gauge_obs.DatumRejected as e:  # a changed datum fails, as datum_mismatch does
            row.update(verdict="fail", reasons=[str(e)])
        except Exception as e:
            traceback.print_exc()
            row.update(verdict="error", reasons=[f"{type(e).__name__}: {e}"])
        print(f"  {rid} {gauge['id']}: {row['verdict']} "
              f"bias {fmt(row.get('bias_m'))} p95 {fmt(row.get('p95_calm_m'))} n {row.get('n', 0)}",
              file=sys.stderr)
        rows.append(row)
    if hasattr(model, "close"):
        model.close()
    listed = sum(1 for g in gauges if g.get("use", True))
    return region_verdict(rows, listed), rows


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    p.add_argument("--regions", help="comma-separated region ids (default: all with gauges)")
    p.add_argument("--end", help="last day (UTC, exclusive), default: yesterday")
    p.add_argument("--days", type=int, default=WINDOW_DAYS)
    p.add_argument("--out", default="/tmp/validate_datum")
    p.add_argument("--cache", default="/tmp/validate_datum/cache")
    p.add_argument("--gauges", default=DEFAULT_GAUGES)
    p.add_argument("--surface", default=DEFAULT_SURFACE)
    p.add_argument("--manifest", help="list of grids (default: the committed datum_separation.json)")
    p.add_argument("--grid-dir", help="take the grids from this directory when they are there")
    p.add_argument("--dcsm-archive", help="matroos-collector data directory (DCSM regions)")
    p.add_argument("--to-datum", default="lat", choices=sorted(datum_separation.SEPARATION_SOURCES),
                   help="check the grids to this datum (one report per separation source)")
    a = p.parse_args()
    if a.manifest and not os.path.exists(a.manifest):
        sys.exit(f"{a.manifest}: no such manifest")
    manifest = datum_separation.load(a.manifest)
    manifest = {**manifest, "grids": [g for g in manifest["grids"] if g.get("to_datum", "lat") == a.to_datum]}

    today = datetime.now(timezone.utc).replace(hour=0, minute=0, second=0, microsecond=0)
    end = (datetime.strptime(a.end, "%Y-%m-%d").replace(tzinfo=timezone.utc) if a.end
           else today - timedelta(days=1))
    start = end - timedelta(days=a.days)
    with open(a.gauges) as f:
        all_gauges = json.load(f)["regions"]
    _, surface = msl_lat_surface.read(a.surface)
    wanted = set(a.regions.split(",")) if a.regions else None
    if wanted:
        known = {g["region_id"] for g in manifest["grids"]} & set(all_gauges)
        if wanted - known:
            p.error(f"unknown region(s) or no gauges: {', '.join(sorted(wanted - known))}")
    os.makedirs(a.out, exist_ok=True)

    label = "LAT" if a.to_datum == "lat" else a.to_datum.upper()
    summary, md = {}, [f"## Gauge check of the {label} separation grids ({start:%Y-%m-%d} to {end:%Y-%m-%d})", ""]
    for grid in manifest["grids"]:
        rid = grid["region_id"]
        if (wanted and rid not in wanted) or rid not in all_gauges:
            continue
        print(f"=== {rid}", file=sys.stderr)
        try:
            verdict, rows = validate_region(grid, all_gauges[rid], surface, start, end, a.cache,
                                            a.grid_dir, a.dcsm_archive)
        except Exception as e:
            traceback.print_exc()
            verdict, rows = f"error: {type(e).__name__}: {e}", []
        summary[rid] = {"verdict": verdict, "sha256": grid["sha256"], "gauges": rows}
        md.append(region_markdown(rid, verdict, rows, start, end))
    with open(os.path.join(a.out, "validation.json"), "w") as f:
        json.dump({"start": start.isoformat(), "end": end.isoformat(), "regions": summary}, f, indent=1)
    with open(os.path.join(a.out, "validation.md"), "w") as f:
        f.write("\n".join(md))
    print("\n".join(f"{rid:24s} {s['verdict']}" for rid, s in summary.items()))
    if any(not s["verdict"].startswith("pass") for s in summary.values()):
        sys.exit(2)


if __name__ == "__main__":
    main()
