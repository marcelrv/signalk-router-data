#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Tide-gauge observations for validate_datum.py (#56): water level on the
gauge's chart datum, as (unix seconds, metres) arrays.

Readers:
  - cmems_insitu: Copernicus Marine In Situ TAC tide gauges (`TG`), public
    native bucket, no login. The last ~31 days come as daily files under
    `latest/`, older months under `monthly/TG/`. Each file states its datum
    in `SLEV.sea_level_datum`. Only SLEV_QC == 1 (good) is kept.
  - shom_refmar: Shom REFMAR / data.shom.fr, public API, heights above the
    hydrographic zero (chart datum). Raw real-time data (source 1), not
    quality-controlled, so it goes through despike().
  - rws_ddapi: Rijkswaterstaat WaterWebservices (ddapi20), public API, CC0:
    measured water level (WATHTE, ProcesType "meting", 10 min) in cm above
    NAP. Recent data are not yet validated by RWS ("Ongecontroleerd"); only
    quality code 00 is kept, and despike() runs as for every reader.
  - coops: NOAA CO-OPS data API (public, no key): water level (6 min) on the
    gauge's datum (`datum`: MLLW on the coasts, LWD on the Great Lakes), as
    the station's datum page defines it. Recent data are preliminary, not
    verified by CO-OPS; samples CO-OPS flags as flat, too fast or out of
    limits are dropped.
  - kartverket: Kartverket's water-level API (vannstand.kartverket.no,
    CC BY 4.0): observed water level (10 min) in cm above LAT (refcode LAT,
    `datum` "LAT"), asked for by the gauge's position; the answer must name
    the gauge's station (a position without a gauge of its own answers with
    a neighbour's). Recent data are not yet quality-controlled.

Every reader's result goes through despike() as well, so one stuck or
spiking sample cannot dominate a percentile.

Requires: numpy, netCDF4 (cmems_insitu only).
"""

import json
import os
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone

import numpy as np

USER_AGENT = "signalk-router-data (https://github.com/marcelrv/signalk-router-data)"

INSITU_BASE = "https://s3.waw3-1.cloudferro.com/mdl-native-03/native"
INSITU_PRODUCTS = {
    "NWS": "INSITU_NWS_PHYBGCWAV_DISCRETE_MYNRT_013_036/cmems_obs-ins_nws_phybgcwav_mynrt_na_irr_202311",
    "IBI": "INSITU_IBI_PHYBGCWAV_DISCRETE_MYNRT_013_033/cmems_obs-ins_ibi_phybgcwav_mynrt_na_irr_202311",
    "MED": "INSITU_MED_PHYBGCWAV_DISCRETE_MYNRT_013_035/cmems_obs-ins_med_phybgcwav_mynrt_na_irr_202311",
    "BAL": "INSITU_BAL_PHYBGCWAV_DISCRETE_MYNRT_013_032/cmems_obs-ins_bal_phybgcwav_mynrt_na_irr_202311",
}
# Products in another bucket than INSITU_BASE's (checked 2026-12-25).
INSITU_BASES = {"BAL": "https://s3.waw3-1.cloudferro.com/mdl-native-08/native"}


def insitu_base(product):
    """Base URL the product's index `file_name`s are relative to."""
    return INSITU_BASES.get(product, INSITU_BASE)


# `SLEV.sea_level_datum` values that are the chart datum of the country's
# charts (seen 2026-12-18). Anything else needs a per-gauge offset first.
CHART_DATUM_NAMES = {"admiralty chart datum", "chart datum", "chart datum 2025"}


def is_bscd2000(datum):
    """True for a `SLEV.sea_level_datum` on the Baltic Sea Chart Datum 2000,
    which the In Situ BAL gauges name with the national realisation in
    brackets: `BSCD2000(RH2000)`, `BSCD2000(N2000)`, `BSCD2000(EH2000)`,
    `BSCD2000(LAS2000,5)`, `BSCD2000(PL-EVRF2007-NH)`, `BSCD2000(DVR90)`
    (seen 2026-12-25)."""
    return (datum or "").strip().upper().startswith("BSCD2000")
# Chart datums of CO-OPS gauges (`coops` reader only): MLLW on the US coasts,
# LWD on the Great Lakes (#55). Not chart datum for a gauge of a LAT region.
COOPS_CHART_DATUMS = {"mllw", "lwd"}

SHOM_API = "https://services.data.shom.fr/maregraphie"
RWS_API = "https://ddapi20-waterwebservices.rijkswaterstaat.nl/ONLINEWAARNEMINGENSERVICES/OphalenWaarnemingen"
# One ddapi20 request per this many days (a 49-day request of 10-min data
# answered fine on 2026-12-24; shorter pieces keep each answer small).
RWS_CHUNK_DAYS = 16
# A chunk is cached only once it ended this long ago: RWS checks and corrects
# recent measurements ("Ongecontroleerd") in the weeks after.
RWS_CACHE_AFTER_DAYS = 30
SHOM_SOURCE = 1
COOPS_API = "https://api.tidesandcurrents.noaa.gov/api/prod/datagetter"
# The API serves at most 31 days of 6-min data per request.
COOPS_CHUNK_DAYS = 30
# CO-OPS asks callers to name their application; a generic name.
COOPS_APPLICATION = "signalk_router_data"
# A chunk is cached only once it ended this long ago and all its data are
# verified (preliminary data get verified and corrected later).
COOPS_CACHE_AFTER_DAYS = 30
KARTVERKET_API = "https://vannstand.kartverket.no/tideapi.php"
# One request per month or less (a month of 10-min data is ~4,500 samples).
KARTVERKET_CHUNK_DAYS = 31
# Answers for windows that ended this long ago are cached; newer ones may still change.
KARTVERKET_CACHE_AFTER_DAYS = 30

# despike(): a sample further than this from the median of its window is dropped.
SPIKE_M = 0.3
SPIKE_WINDOW_S = 3 * 3600
# drop_stuck(): this long a run of identical readings is a stuck sensor.
STUCK_S = 3 * 3600
# drop_gross(): readings further than GROSS_RANGES x the half range (p5..p95)
# plus GROSS_M from the median are out of range (a radar losing its echo).
GROSS_RANGES = 3.0
GROSS_M = 1.5
# Faster gauges are averaged to this step first.
BIN_S = 600
# The In Situ indexes change daily; the files they list do not.
INDEX_MAX_AGE_S = 6 * 3600


def _get(url, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def _cached(url, cache_dir, name, max_age_s=None):
    """url's body, cached as cache_dir/name. max_age_s: refetch a cached copy
    older than this (for files the publisher updates, such as indexes)."""
    import time
    path = os.path.join(cache_dir, name) if cache_dir else None
    if path and os.path.exists(path) and (
            max_age_s is None or time.time() - os.path.getmtime(path) < max_age_s):
        with open(path, "rb") as f:
            return f.read()
    data = _get(url)
    if path:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "wb") as f:
            f.write(data)
        os.replace(tmp, path)
    return data


def despike(t, v, limit=SPIKE_M, window_s=SPIKE_WINDOW_S):
    """Drop samples more than `limit` off a quadratic fitted through the
    other samples within ±window_s/2 (over 3 h a quadratic follows even a
    large tide to a few cm). Windows with fewer than 5 other samples (hourly
    data) are left alone."""
    t = np.asarray(t, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    keep = np.isfinite(v)
    t, v = t[keep], v[keep]
    if t.size < 6:
        return t, v
    half = window_s / 2
    lo = np.searchsorted(t, t - half, side="left")
    hi = np.searchsorted(t, t + half, side="right")
    ok = np.ones(t.size, dtype=bool)
    for i in range(t.size):
        idx = np.r_[lo[i]:i, i + 1:hi[i]]
        if idx.size < 5:
            continue
        x = (t[idx] - t[i]) / 3600.0
        c = np.polyfit(x, v[idx], 2)
        if abs(v[i] - c[2]) > limit:
            ok[i] = False
    return t[ok], v[ok]


# ---------------------------------------------------------------------------
# CMEMS In Situ TAC
# ---------------------------------------------------------------------------

def insitu_index(product, kind, cache_dir=None):
    """Rows of index_<kind>.txt (kind: latest or monthly) as dicts."""
    url = f"{insitu_base(product)}/{INSITU_PRODUCTS[product]}/index_{kind}.txt"
    raw = _cached(url, cache_dir, f"insitu/{product}_index_{kind}.txt", INDEX_MAX_AGE_S).decode()
    cols = None
    rows = []
    for line in raw.splitlines():
        if line.startswith("#"):
            # The column line: "# product_id,file_name,..." (IBI, NWS) or
            # "#catalog_id,file_name,..." (MED).
            if ",file_name," in line:
                cols = [c.strip() for c in line.lstrip("#").split(",")]
            continue
        parts = line.split(",")
        if cols and len(parts) >= len(cols):
            row = dict(zip(cols, parts[:len(cols) - 1] + [",".join(parts[len(cols) - 1:])]))
            rows.append(row)
    return rows


def read_insitu_file(data):
    """(t, v, datum) of one In Situ TAC NetCDF file's good SLEV samples."""
    import netCDF4
    ds = netCDF4.Dataset("memory", memory=data)
    try:
        if "SLEV" not in ds.variables:
            return np.array([]), np.array([]), None
        slev = ds["SLEV"]
        datum = getattr(slev, "sea_level_datum", None)
        v = np.ma.filled(slev[:].astype(np.float64), np.nan)
        qc = np.ma.filled(ds["SLEV_QC"][:], 9) if "SLEV_QC" in ds.variables else None
        if qc is not None and qc.ndim == 2 and (v.ndim == 1 or qc.shape[1] != v.shape[1]):
            qc = qc[:, 0]  # QC on one depth level only: it applies to the series
        if v.ndim == 2:
            # Some files (DGT Cascais, Lagos) hold SLEV on several DEPTH levels,
            # with the data in one of them: take the one with most good samples.
            if qc is not None and qc.ndim == 1:
                qc = np.repeat(qc[:, None], v.shape[1], axis=1)
            ok = np.isfinite(v) if qc is None else np.isfinite(v) & (qc == 1)
            if "TIME_QC" in ds.variables:
                ok &= np.isin(np.ma.filled(ds["TIME_QC"][:], 9), (1, 2))[:, None]
            j = int(np.argmax(ok.sum(axis=0)))
            v = v[:, j]
            if qc is not None:
                qc = qc[:, j]
        good = np.isfinite(v)
        if qc is not None:
            good &= qc == 1
        if "TIME_QC" in ds.variables:
            tqc = np.ma.filled(ds["TIME_QC"][:], 9)
            good &= np.isin(tqc, (1, 2))
        tv = ds["TIME"]
        t = netCDF4.date2num(netCDF4.num2date(tv[:], tv.units, only_use_cftime_datetimes=False,
                                              only_use_python_datetimes=True),
                             "seconds since 1970-01-01 00:00:00")
        t = np.asarray(t, dtype=np.float64)
        return t[good], v[good], datum
    finally:
        ds.close()


def cmems_insitu(gauge, start, end, cache_dir=None):
    """Observations of an In Situ TAC tide gauge between start and end
    (datetimes, UTC). gauge: {"product", "platform"} as in gauges.json."""
    product, platform = gauge["product"], gauge["platform"]
    latest = {r["file_name"].rsplit("/", 1)[-1]: r["file_name"]
              for r in insitu_index(product, "latest", cache_dir) if f"/{platform}_" in r["file_name"]}
    monthly = None
    files, day = [], start.replace(hour=0, minute=0, second=0, microsecond=0)
    while day < end:
        name = f"{platform}_{day:%Y%m%d}.nc"
        if name in latest:
            files.append(latest[name])
        else:
            if monthly is None:
                monthly = {r["file_name"].rsplit("/", 1)[-1]: r["file_name"]
                           for r in insitu_index(product, "monthly", cache_dir)
                           if f"/{platform}_" in r["file_name"]}
            m = monthly.get(f"{platform}_{day:%Y%m}.nc")
            if m and m not in files:
                files.append(m)
        day += timedelta(days=1)
    ts, vs, datums = [], [], set()
    for f in files:
        # file_name in the index is relative to the bucket's native/ prefix.
        # Cached per product: a gauge can be in two products (Algeciras: IBI, MED).
        data = _cached(f"{insitu_base(product)}/{f}", cache_dir, f"insitu/{product}/{os.path.basename(f)}")
        t, v, datum = read_insitu_file(data)
        ts.append(t)
        vs.append(v)
        if datum:
            datums.add(datum)
    if not ts:
        return np.array([]), np.array([]), datums
    t, v = np.concatenate(ts), np.concatenate(vs)
    order = np.argsort(t, kind="stable")
    t, v = t[order], v[order]
    t, idx = np.unique(t, return_index=True)
    v = v[idx]
    sel = (t >= start.timestamp()) & (t < end.timestamp())
    return t[sel], v[sel], datums


# ---------------------------------------------------------------------------
# Shom REFMAR
# ---------------------------------------------------------------------------

def shom_station(station):
    """Station metadata (verticalRef, niveau_moyen = MSL above chart datum, ...)."""
    return json.loads(_get(f"{SHOM_API}/service/completetidegauge/{int(station)}"))


def parse_shom(payload):
    """(t, v) of a Shom observation/json answer."""
    rows = payload.get("data", [])
    t = np.array([datetime.strptime(r["timestamp"], "%Y/%m/%d %H:%M:%S")
                  .replace(tzinfo=timezone.utc).timestamp() for r in rows], dtype=np.float64)
    v = np.array([np.nan if r["value"] is None else float(r["value"]) for r in rows], dtype=np.float64)
    return t, v


def shom_refmar(gauge, start, end, cache_dir=None):
    """Hourly observations of a Shom station (gauge["station"]), metres above
    the hydrographic zero."""
    q = urllib.parse.urlencode({
        "sources": SHOM_SOURCE, "interval": 60,
        "dtStart": start.strftime("%Y-%m-%dT%H:%M:%SZ"), "dtEnd": end.strftime("%Y-%m-%dT%H:%M:%SZ")})
    url = f"{SHOM_API}/observation/json/{int(gauge['station'])}?{q}"
    name = f"shom/{int(gauge['station'])}_{start:%Y%m%d%H}_{end:%Y%m%d%H}.json"
    t, v = parse_shom(json.loads(_cached(url, cache_dir, name)))
    sel = (t >= start.timestamp()) & (t < end.timestamp())
    return t[sel], v[sel], {"zero_hydrographique"}


# ---------------------------------------------------------------------------
# Rijkswaterstaat ddapi20
# ---------------------------------------------------------------------------

def parse_rws(payload):
    """(t, v metres, datums) of the measured water level in a ddapi20
    OphalenWaarnemingen answer: ProcesType "meting" only (an answer also holds
    the forecast and the astronomical tide), quality code 00, no fill values."""
    t, v, datums = [], [], set()
    if not isinstance(payload, dict):  # not an answer: no data
        payload = {}
    for w in payload.get("WaarnemingenLijst") or []:
        meta = w.get("AquoMetadata") or {}
        if meta.get("ProcesType") != "meting":
            continue
        ref = (meta.get("Hoedanigheid") or {}).get("Code")
        if ref:
            datums.add(ref)
        for m in w.get("MetingenLijst") or []:
            x = (m.get("Meetwaarde") or {}).get("Waarde_Numeriek")
            if x is None or abs(x) >= 900 or (m.get("WaarnemingMetadata") or {}).get("Kwaliteitswaardecode") != "00":
                continue  # 999999999 = no value
            when = datetime.fromisoformat(m["Tijdstip"])
            if when.tzinfo is None:  # ddapi20 gives an offset; without one it is not local time
                when = when.replace(tzinfo=timezone.utc)
            t.append(when.timestamp())
            v.append(x / 100.0)
    t, v = np.array(t, dtype=np.float64), np.array(v, dtype=np.float64)
    order = np.argsort(t, kind="stable")
    t, idx = np.unique(t[order], return_index=True)
    return t, v[order][idx], datums


def _post_json(url, body, timeout=240):
    req = urllib.request.Request(url, data=json.dumps(body).encode(), method="POST",
                                 headers={"User-Agent": USER_AGENT, "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def rws_ddapi(gauge, start, end, cache_dir=None):
    """Measured water level (m above NAP) of the RWS location gauge["code"]."""
    start, end = start.astimezone(timezone.utc), end.astimezone(timezone.utc)
    ts, vs, datums = [np.zeros(0)], [np.zeros(0)], set()
    a = start
    while a < end:
        b = min(a + timedelta(days=RWS_CHUNK_DAYS), end)
        name = f"rws/{gauge['code']}_{a:%Y%m%d%H}_{b:%Y%m%d%H}.json"
        path = os.path.join(cache_dir, name) if cache_dir else None
        if path and os.path.exists(path):
            with open(path, "rb") as f:
                raw = f.read()
        else:
            body = {"Locatie": {"Code": gauge["code"]},
                    "AquoPlusWaarnemingMetadata": {"AquoMetadata": {
                        "Compartiment": {"Code": "OW"}, "Grootheid": {"Code": "WATHTE"},
                        "Hoedanigheid": {"Code": "NAP"}}},
                    "Periode": {"Begindatumtijd": a.strftime("%Y-%m-%dT%H:%M:%S.000+00:00"),
                                "Einddatumtijd": b.strftime("%Y-%m-%dT%H:%M:%S.000+00:00")}}
            raw = _post_json(RWS_API, body) or b"{}"  # an empty answer: no data
            # Cache only a complete, successful answer: not an error, and not a
            # chunk whose last day may still be filling in.
            final = b < datetime.now(timezone.utc) - timedelta(days=RWS_CACHE_AFTER_DAYS)
            doc = json.loads(raw)
            if path and final and isinstance(doc, dict) and doc.get("Succesvol"):
                os.makedirs(os.path.dirname(path), exist_ok=True)
                with open(f"{path}.{os.getpid()}.tmp", "wb") as f:
                    f.write(raw)
                os.replace(f"{path}.{os.getpid()}.tmp", path)
        t, v, d = parse_rws(json.loads(raw))
        ts.append(t)
        vs.append(v)
        datums |= d
        a = b
    t, v = np.concatenate(ts), np.concatenate(vs)
    t, idx = np.unique(t, return_index=True)
    v = v[idx]
    sel = (t >= start.timestamp()) & (t < end.timestamp())
    return t[sel], v[sel], datums


# ---------------------------------------------------------------------------
# NOAA CO-OPS
# ---------------------------------------------------------------------------

def parse_coops(payload):
    """(t, v metres) of a CO-OPS datagetter `water_level` answer (metric, gmt).
    Samples without a value, or flagged flat (F), rate of change (R) or
    limit (L) in `f` ("O,F,R,L"), are dropped. An `error` answer is no data
    when it says no data was found, else it raises."""
    t, v = [], []
    if not isinstance(payload, dict):
        raise ValueError(f"CO-OPS: unexpected answer {str(payload)[:80]!r}")
    err = payload.get("error")
    if isinstance(err, dict):
        err = err.get("message") or str(err)
    if err and "no data was found" not in str(err).lower():
        # A wrong station or datum ("There is no MLLW for the station"), a range limit, ...
        raise ValueError(f"CO-OPS: {err}")
    for row in payload.get("data") or []:
        x = row.get("v")
        if x in (None, ""):
            continue
        flags = (row.get("f") or "0,0,0,0").split(",")
        if any(f.strip() == "1" for f in flags[1:4]):
            continue
        when = datetime.strptime(row["t"], "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc)
        t.append(when.timestamp())
        v.append(float(x))
    t, v = np.array(t, dtype=np.float64), np.array(v, dtype=np.float64)
    order = np.argsort(t, kind="stable")
    t, idx = np.unique(t[order], return_index=True)
    return t, v[order][idx]


def coops(gauge, start, end, cache_dir=None):
    """Water level (m) of CO-OPS station gauge["station"] on gauge["datum"]."""
    start, end = start.astimezone(timezone.utc), end.astimezone(timezone.utc)
    datum = gauge["datum"].upper()
    ts, vs = [np.zeros(0)], [np.zeros(0)]
    a = start
    while a < end:
        b = min(a + timedelta(days=COOPS_CHUNK_DAYS), end)
        q = urllib.parse.urlencode({
            "product": "water_level", "datum": datum, "station": gauge["station"],
            "begin_date": f"{a:%Y%m%d %H:%M}", "end_date": f"{b:%Y%m%d %H:%M}",
            "units": "metric", "time_zone": "gmt", "format": "json",
            "application": COOPS_APPLICATION})
        name = f"coops/{gauge['station']}_{datum}_{a:%Y%m%d%H}_{b:%Y%m%d%H}.json"
        path = os.path.join(cache_dir, name) if cache_dir else None
        if path and os.path.exists(path):
            with open(path, "rb") as f:
                raw = f.read()
        else:
            try:
                raw = _get(f"{COOPS_API}?{q}")
            except urllib.error.HTTPError as e:
                # CO-OPS answers some errors (e.g. a datum the station lacks) with
                # HTTP 400 and the reason in the body: raise with that reason.
                body = e.read() or b"{}"
                try:
                    parse_coops(json.loads(body))
                except ValueError as reason:
                    raise ValueError(f"{reason} (HTTP {e.code})") from None
                raise
            final = b < datetime.now(timezone.utc) - timedelta(days=COOPS_CACHE_AFTER_DAYS)
            doc = json.loads(raw)
            # Only verified data: preliminary values ("q": "p") may still change.
            verified = isinstance(doc, dict) and bool(doc.get("data")) and all(
                r.get("q") == "v" for r in doc["data"])
            if path and final and verified:
                os.makedirs(os.path.dirname(path), exist_ok=True)
                with open(f"{path}.{os.getpid()}.tmp", "wb") as f:
                    f.write(raw)
                os.replace(f"{path}.{os.getpid()}.tmp", path)
        t, v = parse_coops(json.loads(raw))
        ts.append(t)
        vs.append(v)
        a = b
    t, v = np.concatenate(ts), np.concatenate(vs)
    t, idx = np.unique(t, return_index=True)
    v = v[idx]
    sel = (t >= start.timestamp()) & (t < end.timestamp())
    # The API answers on the datum asked for, or with an error.
    return t[sel], v[sel], {gauge["datum"]}


class DatumRejected(ValueError):
    """The publisher answered on another datum or for another station: the
    gauge fails its check (validate_datum), it is not an unavailable gauge."""


def parse_kartverket(raw):
    """(t, v metres, station code, reference level) of a Kartverket
    `locationdata` answer (XML). Only observations (flag "obs") are kept."""
    import xml.etree.ElementTree as ET
    root = ET.fromstring(raw)
    err = root.find(".//error")
    if err is not None:
        raise ValueError(f"Kartverket: {(err.text or '').strip()[:200]}")
    loc = root.find(".//location")
    code = (loc.get("obscode") or loc.get("code")) if loc is not None else None
    ref = (root.findtext(".//reflevelcode") or "").strip()
    t, v = [], []
    for w in root.iter("waterlevel"):
        if w.get("flag") != "obs" or w.get("value") in (None, ""):
            continue
        t.append(datetime.fromisoformat(w.get("time")).timestamp())
        v.append(float(w.get("value")) / 100.0)
    t, v = np.array(t, dtype=np.float64), np.array(v, dtype=np.float64)
    t, idx = np.unique(t, return_index=True)
    return t, v[idx], code, ref


def kartverket(gauge, start, end, cache_dir=None):
    """Water level (m) of Kartverket station gauge["station"] above LAT.

    The grids go to LAT, so the API is asked for LAT (sjøkartnull, the charts'
    datum, lies 0.2-0.3 m below it from Utsira to the Oslofjord). A chunk the
    API has no data for (`<nodata>`) adds nothing; observations not on LAT
    raise."""
    start, end = start.astimezone(timezone.utc), end.astimezone(timezone.utc)
    ts, vs, refs = [np.zeros(0)], [np.zeros(0)], set()
    a = start
    while a < end:
        b = min(a + timedelta(days=KARTVERKET_CHUNK_DAYS), end)
        q = urllib.parse.urlencode({
            "tide_request": "locationdata", "lat": gauge["lat"], "lon": gauge["lon"],
            "datatype": "OBS", "refcode": "LAT", "fromtime": f"{a:%Y-%m-%dT%H:%M}Z",
            "totime": f"{b:%Y-%m-%dT%H:%M}Z", "interval": 10, "lang": "en", "tzone": 0})
        name = f"kartverket/{gauge['station']}_{a:%Y%m%d%H}_{b:%Y%m%d%H}.xml"
        final = b < datetime.now(timezone.utc) - timedelta(days=KARTVERKET_CACHE_AFTER_DAYS)
        raw = _cached(f"{KARTVERKET_API}?{q}", cache_dir if final else None, name)
        try:
            t, v, code, ref = parse_kartverket(raw)
            if code is None and not len(t):  # <nodata>: an outage over the whole chunk
                a = b
                continue
            if len(t) and ref != "LAT":
                raise DatumRejected(f"Kartverket answered on {ref!r}, not LAT")
            if code != gauge["station"]:
                raise DatumRejected(f"Kartverket answered for station {code!r}, not {gauge['station']!r}")
        except Exception:
            if final and cache_dir:  # a rejected answer is not kept for the next run
                try:
                    os.remove(os.path.join(cache_dir, name))
                except OSError:  # best effort: keep the rejection, not the cleanup error
                    pass
            raise
        if ref:
            refs.add(ref)
        ts.append(t)
        vs.append(v)
        a = b
    t, v = np.concatenate(ts), np.concatenate(vs)
    t, idx = np.unique(t, return_index=True)
    v = v[idx]
    sel = (t >= start.timestamp()) & (t < end.timestamp())
    return t[sel], v[sel], refs


READERS = {"cmems_insitu": cmems_insitu, "shom_refmar": shom_refmar, "rws_ddapi": rws_ddapi,
           "coops": coops, "kartverket": kartverket}


def drop_stuck(t, v, min_s=STUCK_S):
    """Drop runs of identical readings lasting min_s or longer (a stuck or
    saturated sensor; Shom Mare read 5.68 m for two days in Nov 2026)."""
    t = np.asarray(t, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    if t.size < 2:
        return t, v
    starts = np.r_[0, np.nonzero(np.diff(v) != 0)[0] + 1]
    ends = np.r_[starts[1:], t.size]
    keep = np.ones(t.size, dtype=bool)
    for a, b in zip(starts, ends):
        if b - a >= 2 and t[b - 1] - t[a] >= min_s:
            keep[a:b] = False
    return t[keep], v[keep]


def drop_gross(t, v, ranges=GROSS_RANGES, extra_m=GROSS_M):
    """Drop readings far outside the gauge's own range: more than
    ranges x half its p5..p95 range plus extra_m from its median. Shom Mare
    read 5.68 m for a day in Nov 2026 against a 1 m tide; a surge of
    a metre or two stays in."""
    t = np.asarray(t, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    if t.size < 24:
        return t, v
    p5, med, p95 = np.percentile(v, [5, 50, 95])
    keep = np.abs(v - med) <= ranges * (p95 - p5) / 2 + extra_m
    return t[keep], v[keep]


def bin_mean(t, v, step_s=BIN_S):
    """Mean of the samples in each step_s bin, stamped at the bin centre.
    Used when a gauge reports faster than step_s (Shom 1 min)."""
    if t.size < 2 or np.median(np.diff(t)) >= step_s:
        return t, v
    k = np.floor(t / step_s).astype(np.int64)
    keys, inv = np.unique(k, return_inverse=True)
    sums = np.bincount(inv, weights=v)
    counts = np.bincount(inv)
    return keys * step_s + step_s / 2, sums / counts


def observations(gauge, start, end, cache_dir=None):
    """(t, v) on the gauge's chart datum, despiked, plus the datum names seen."""
    t, v, datums = READERS[gauge["source"]](gauge, start, end, cache_dir)
    keep = np.isfinite(v)
    t, v = drop_stuck(t[keep], v[keep])
    t, v = drop_gross(t, v)
    t, v = bin_mean(t, v)
    t, v = despike(t, v)
    return t, v + float(gauge.get("to_chart_datum_m", 0.0)), datums
