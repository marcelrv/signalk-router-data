# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
The CMEMS model run (bulletin) behind a subset, for the GRIB2 reference time
(issue #68).

The dataset metadata (STAC, `copernicusmarine describe`) names no run per
update. The native file names do, for three of the four products:

    IBI  CMEMS_v7r1_IBI_PHY_NRT_NL_01hav_<day>_<day>_R<bulletin>_FC01.nc
    MED  <day>_2dh-CMCC--RFVL-MFSeas11-MEDATL-b<bulletin>_fc-sv12.00.nc
    NWS  metoffice_foam1_amm15_NWS_SSC_b<bulletin>_hi<day>.nc

The forecast of a bulletin starts at 00:00 UTC of its date (IBI FC01 and MED
`_fc` start on that day; NWS ends exactly 7 days later, its stated forecast
length; checked 21 and 22 Dec 2026), so that is the reference time, with
significance 1. BAL names no run anywhere and is not handled here.

copernicusmarine.subset reads the ARCO store, not the native files, and the
ARCO ingest runs some time after the native upload (20-30 minutes on
22 Dec 2026). So a bulletin is only used when the ARCO store has it, and
never later than the data:

1. the ARCO state (version, last ingest time, last time step) is the same
   before and after the subset, and no ARCO update is in progress;
2. one native file per day of the requested times, all of the same bulletin B,
   and B (00:00 UTC) is not after the first time;
3. every one of those files was uploaded before the last ARCO ingest;
4. the newest day in the listing is B's, and the ARCO time axis reaches past
   00:00 UTC of that day, which the previous bulletin does not cover.

Anything else (a failed request, an unknown file name, a guard that fails)
gives None: the caller then keeps the time of its first step with
significance 255. ENABLED = False (set by the tests) skips every request.

Requires: numpy; copernicusmarine for the version lookup. The STAC item and
the native listing are public and need no login.
"""

import datetime as _dt
import json
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np

ENABLED = True
TIMEOUT_S = 30
# Pages per month folder (1000 names each; a folder holds about 60): a listing
# that keeps paging fails the lookup (255) instead of holding up the release.
MAX_PAGES = 10

# File name -> (day, bulletin), both YYYYMMDD.
_PATTERNS = {
    "ibi": (re.compile(r"_(\d{8})_\d{8}_R(\d{8})_(?:FC|HC|AN)\d{2}\.nc$"), 1, 2),
    "med": (re.compile(r"^(\d{8})_[^/]*-b(\d{8})_(?:fc|an)-[^/]*\.nc$"), 1, 2),
    "nws": (re.compile(r"_b(\d{8})_hi(\d{8})\.nc$"), 2, 1),
}
FAMILIES = tuple(_PATTERNS)

_S3_NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"
_DAY = np.timedelta64(1, "D")


def _log(msg):
    print(msg, file=sys.stderr)


def _get(url):
    with urllib.request.urlopen(url, timeout=TIMEOUT_S) as r:
        return r.read()


def _ts(s):
    """ISO 8601 UTC string -> datetime64[ms]."""
    return np.datetime64(s.replace("Z", "").replace("+00:00", ""), "ms")


def parse_name(family, name):
    """(day, bulletin) as datetime64[D] from a native file name, or None."""
    pat, i_day, i_b = _PATTERNS[family]
    m = pat.search(name.rsplit("/", 1)[-1])
    if m is None:
        return None
    return (np.datetime64(f"{m.group(i_day)[:4]}-{m.group(i_day)[4:6]}-{m.group(i_day)[6:]}", "D"),
            np.datetime64(f"{m.group(i_b)[:4]}-{m.group(i_b)[4:6]}-{m.group(i_b)[6:]}", "D"))


def default_part(dataset_id, describe=None):
    """The version `subset` reads (the newest released, not retired one) as
    {"label", "url_metadata", "native"}. describe is copernicusmarine.describe
    (injectable for tests)."""
    if describe is None:
        import copernicusmarine
        describe = copernicusmarine.describe
    d = describe(dataset_id=dataset_id, disable_progress_bar=True)
    d = d.model_dump(mode="json") if hasattr(d, "model_dump") else d
    now = np.datetime64(_dt.datetime.now(_dt.timezone.utc).replace(tzinfo=None), "ms")
    found = []
    for p in d["products"]:
        for ds in p["datasets"]:
            if ds["dataset_id"] != dataset_id:
                continue
            for v in ds["versions"]:
                for part in v["parts"]:
                    if part.get("name") != "default":
                        continue
                    rel, ret = part.get("released_date"), part.get("retired_date")
                    if rel and _ts(rel) > now or ret and _ts(ret) <= now:
                        continue
                    native = [s["uri"] for s in part.get("services", [])
                              if s.get("service_name") == "original-files"]
                    if len(native) == 1 and part.get("url_metadata"):
                        found.append({"label": v["label"], "url_metadata": part["url_metadata"],
                                      "native": native[0],
                                      "updating": part.get("arco_updating_start_date")})
    if not found:
        raise ValueError(f"no released default version of {dataset_id}")
    return max(found, key=lambda f: f["label"])


def arco_state(url_metadata, get=_get):
    """(last ARCO ingest, last time step) from the dataset's STAC item."""
    p = json.loads(get(url_metadata))["properties"]
    return _ts(p["admp_updated_data"]), _ts(p["end_datetime"])


def native_listing(native_uri, first_day, last_day, get=_get):
    """{file name: upload time} of the native files under the YYYY/MM/
    folders from first_day to last_day (datetime64[D]), anonymous S3 listing."""
    u = urllib.parse.urlsplit(native_uri)
    bucket, _, root = u.path.lstrip("/").partition("/")
    out = {}
    month = first_day.astype("datetime64[M]")
    while month <= last_day.astype("datetime64[M]"):
        prefix = f"{root}/{str(month).replace('-', '/')}/"
        token, seen = None, set()
        for _ in range(MAX_PAGES):
            q = {"list-type": "2", "prefix": prefix, "max-keys": "1000"}
            if token:
                q["continuation-token"] = token
            root_el = ET.fromstring(get(f"{u.scheme}://{u.netloc}/{bucket}?{urllib.parse.urlencode(q)}"))
            for c in root_el.iter(f"{_S3_NS}Contents"):
                key = c.find(f"{_S3_NS}Key").text
                out[key.rsplit("/", 1)[-1]] = _ts(c.find(f"{_S3_NS}LastModified").text)
            if root_el.findtext(f"{_S3_NS}IsTruncated") != "true":
                break
            token = root_el.findtext(f"{_S3_NS}NextContinuationToken")
            if not token or token in seen:
                raise ValueError(f"truncated listing of {prefix} without a new continuation token")
            seen.add(token)
        else:
            raise ValueError(f"listing of {prefix} longer than {MAX_PAGES} pages")
        month += np.timedelta64(1, "M")
    return out


def bulletin_for(family, times, listing, before, after):
    """The bulletin (00:00 UTC, datetime64[m]) behind `times` (valid times of
    the subset), or (None, reason). `listing` is native_listing(); `before`
    and `after` are arco_state() around the subset. Pure: no requests."""
    times = np.asarray(times).astype("datetime64[m]")
    if times.size == 0:
        return None, "no time steps"
    if before != after:
        return None, "the ARCO store was updated during the request"
    updated, arco_end = after
    files = {}
    for name, modified in listing.items():
        parsed = parse_name(family, name)
        if parsed is not None:
            files.setdefault(parsed[0], []).append((parsed[1], name, modified))
    # The day file each time is in: NWS files hold 01:00..24:00 (instantaneous),
    # so a step at 00:00 closes the previous day's file; IBI/MED hold the
    # HH:30 means of their own day.
    shift = np.timedelta64(1, "m") if family == "nws" else np.timedelta64(0, "m")
    days = sorted({(t - shift).astype("datetime64[D]") for t in times})
    used = []
    for d in days:
        got = files.get(d, [])
        if len(got) != 1:
            return None, f"{len(got)} native files for {d}"
        used.append(got[0])
    bulletins = {b for b, _, _ in used}
    if len(bulletins) != 1:
        return None, f"the requested days come from bulletins {sorted(str(b) for b in bulletins)}"
    b = bulletins.pop()
    run = b.astype("datetime64[m]")
    if run > times.min():
        return None, f"bulletin {b} starts after the first step {times.min()}"
    late = [n for _, n, m in used if not m < updated]
    if late:
        return None, f"{late[0]} uploaded after the last ARCO ingest ({updated})"
    # The newest day of the whole listing, not just of B: while B+1 is half
    # uploaded its newest day may still be B's, or already B+1's.
    last_day = max(files)
    if {bb for bb, _, _ in files[last_day]} != {b}:
        return None, f"the newest native day {last_day} is not from bulletin {b}"
    if not arco_end > last_day.astype("datetime64[ms]"):
        return None, f"the ARCO time axis ends {arco_end}, before bulletin {b}'s last day {last_day}"
    return run, None


class Probe:
    """Around one subset of one dataset: before() and after() read the ARCO
    state, run_for(times) gives the bulletin or None (and logs which). Every
    request error is caught: the result is then None. The version is looked
    up on both sides of the subset (about half a second each), so a version
    released during the request gives None, not another version's bulletin."""

    def __init__(self, label, dataset_id, family):
        self.label, self.dataset_id, self.family = label, dataset_id, family
        self.state = {}
        self.part = None
        self.error = None if ENABLED else "lookup disabled"
        if family not in _PATTERNS and self.error is None:
            self.error = f"no bulletin in the {family} file names"

    def _read(self, key):
        if self.error is not None:
            return
        try:
            part = default_part(self.dataset_id)
            if self.part is not None and part != self.part:
                self.error = f"dataset version changed during the request ({self.part['label']} -> {part['label']})"
                return
            if part.get("updating"):
                self.error = f"ARCO update in progress since {part['updating']}"
                return
            self.part = part
            self.state[key] = arco_state(part["url_metadata"])
        except Exception as e:
            self.error = f"ARCO state: {type(e).__name__}: {e}"

    def before(self):
        self._read("before")

    def after(self):
        self._read("after")

    def run_for(self, times):
        run, reason = None, self.error
        if reason is None:
            try:
                times = np.asarray(times)
                first = (times.min().astype("datetime64[D]") - 2 * _DAY)
                last = (times.max().astype("datetime64[D]") + 15 * _DAY)
                # Listed per subset, after it: a listing from an earlier
                # region could predate an upload or ingest since.
                listing = native_listing(self.part["native"], first, last)
                run, reason = bulletin_for(self.family, times, listing,
                                           self.state.get("before"), self.state.get("after"))
            except Exception as e:
                run, reason = None, f"{type(e).__name__}: {e}"
        if run is None:
            _log(f"  {self.label}: model run of {self.dataset_id} unknown ({reason}); "
                 f"reference time marked missing (255)")
        else:
            _log(f"  {self.label}: model run of {self.dataset_id}: {run} UTC")
        return run
