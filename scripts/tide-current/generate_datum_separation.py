#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Datum separation grids (`grib2-datum-separation`, catalog section 10): for each
water-level region listed in SOURCES, one static GRIB2 message on the grid of
the region's water-level file that turns its level into a level above LAT
(or, for CMEMS BAL, above BSCD2000; target_of()):

    level_to = level_from + separation

  - from `msl` (STOFS): separation = how far LAT lies below MSL, from the
    MSL-LAT surface (datums/msl-lat.gz, scripts/EOT20).
  - from `model_native` (CMEMS `zos`, above the model geoid): the level about
    mean sea level is zos minus the model's mean dynamic topography (MDT, in
    the product's static files), so separation = MSL-LAT - MDT.
  - from `model_native` (CMEMS MED `zos`): the model's mean in place of the
    MDT, separation = MSL-LAT - mean(zos) over CMEMS_MEAN's pinned months.
    MED `zos` sits about 0.37 m below its static MDT in every month and
    sub-basin, while zos minus its own mean matches the tide gauges (#52).
  - from `model_native` (MET Norway NorKyst v3 `zeta`, whose zero lies
    0.10-0.24 m below the tide gauges' mean on NN2000, #54): separation = MSL-LAT
    from the `norway` layer of the surface (Kartverket "Middelvann over LAT")
    minus the model's own mean over a year, put on each region's water-level
    grid by norkyst_mean.py and pinned by sha256 in norkyst_mean.json
    (NATIVE_MEANS), minus a seasonal margin (NATIVE_MEAN_MARGIN_M). Every
    build checks that the live model grid is the one of the pinned mean
    (NATIVE_MEAN_LIVE_GRID). `official_grid`: only nodes inside the `norway`
    layer get a value (no Swedish or Russian coast), so coverage is judged
    against MIN_COVERAGE_CLIPPED, or MIN_COVERAGE_REGION where a region has
    its own floor. A mean older than MEAN_MAX_AGE_DAYS after its
    window is refused: Kartverket's MSL is for 1996-2014 and land uplift and
    sea-level rise move today's sea level against it, and the model mean
    follows the ocean's year-to-year level, so the grid is recomputed and
    checked again.
  - from `model_native` (RWS DCSM-FM `sep`, near NAP): separation = NAP-LAT
    from the `netherlands` layer of the surface (NLGEO2018 - NLLAT2018, the
    surface of the Dutch charts) plus a per-gauge offset of sep from NAP,
    spread by inverse distance (GAUGE_OFFSETS, made by dcsm_datum_offsets.py,
    which also states the seasonal margin). `official_grid`: only nodes inside
    NLLAT2018 get a value (up to a few cells past its raster edge, as
    msl_lat_surface samples it; no German Ems, Belgian coast west of ~3.3 E
    or Scheldt beyond the border), none in NO_SEPARATION (inner Ems/Dollard,
    Haringvliet/Hollandsch Diep),
    so coverage is judged against MIN_COVERAGE_CLIPPED there.
  - from `model_native` (CMEMS BAL `sla`, above the model geoid) to
    `bscd2000`: no surface, the separation is the per-gauge offset of sla
    from BSCD2000 alone (bal_datum_offsets.py), spread by inverse distance
    over all the gauges of the table (`gauge_offsets`). A region needs
    MIN_OFFSET_GAUGES of them inside it. None in NO_SEPARATION (waters whose
    charts are not known to be on BSCD2000), and none from a table older than
    OFFSETS_MAX_AGE_DAYS.

The grid is read from the region's published water-level file, so the two
agree node for node. A grid is written only where both parts have a value at
nearly every wet node of that file (MIN_COVERAGE). Each run writes
`<rid>_sep_<from tag>_<to tag>_<hash>.grb2` and `datum_separation.json`, the list of
grids with their hashes. A copy of that list is committed beside this script:
datum_separation.py builds the catalog source and the water-level files'
`datum_conversions` from it. The same inputs give the same bytes, so a
rebuild with --check tells whether the committed list still holds.

Usage:
    python generate_datum_separation.py [--output-dir DIR] [--regions r1,r2]
        [--surface datums/msl-lat.gz] [--check datum_separation.json]

Requires: numpy, xarray, netCDF4, eccodes.
"""

import argparse
import hashlib
import http.client
import json
import os
import re
import shutil
import sys
import tempfile
import time
import traceback
import urllib.error
import urllib.request
from datetime import datetime, timezone

import eccodes
import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "sources"))

import cmems_bal  # noqa: E402
import cmems_ibi  # noqa: E402
import cmems_med  # noqa: E402
import cmems_nws  # noqa: E402
import msl_lat_surface  # noqa: E402
import noaa_stofs  # noqa: E402
import norkyst  # noqa: E402
import rws_dcsm  # noqa: E402
from datum_vocab import DATUM_TAGS, wl_filename  # noqa: E402
from grib2_writer import (  # noqa: E402
    CATEGORY_SURFACE_PROPERTIES,
    PARAM_SEA_LEVEL_DEVIATION,
    encode_scalar_grib2,
)

MANIFEST_NAME = "datum_separation.json"
HASH_CHARS = 12
DEFAULT_SURFACE = os.path.join(HERE, "..", "..", "datums", "msl-lat.gz")
TO_DATUM = "lat"  # the target unless GAUGE_OFFSET_TARGETS names another
DATUM_METHOD = "tide_model_grid"
# Share of a water-level file's wet cells that must get a separation.
MIN_COVERAGE = 0.98
# The same for a grid clipped to an official surface: the share of wet cells
# inside it is fixed by the surface's extent and NO_SEPARATION (DCSM
# 2026-12-24: 89.9 % Wadden, 89.3 % Delta), so this catches a broken grid,
# not the clip.
MIN_COVERAGE_CLIPPED = 0.85
# Clipped regions with more wet cells outside the official surface than that
# leaves room for: norkyst_south takes in the Swedish west coast and the
# Danish Skagen waters, none in Kartverket's grid (76.5 % inside, 2026-12-25).
MIN_COVERAGE_REGION = {"norkyst_south": 0.70}
# Water-level sources whose separation is an official surface plus a
# per-gauge offset of the model level from that surface's height datum:
# currents source id -> (surface layer in msl-lat.gz, offsets file beside this script).
# Layer None: no surface, the offsets are the separation (BAL to BSCD2000).
GAUGE_OFFSETS = {"rws_dcsm": ("netherlands", "dcsm_datum_offsets.json"),
                 "cmems_bal": (None, "bal_datum_offsets.json")}
# Target datum and datum_method of a GAUGE_OFFSETS source, where not
# (TO_DATUM, "official_grid").
GAUGE_OFFSET_TARGETS = {"cmems_bal": ("bscd2000", "gauge_offsets")}
MIN_OFFSET_GAUGES = 3  # as validate_datum.MIN_GAUGES, which dcsm_datum_offsets.py also requires
# Boxes left without a separation although NLLAT2018 covers them. Inner
# Ems/Dollard (east of Delfzijl): DCSM-FM does not resolve it, its tide at
# Nieuwestatenzijl is 0.71 of the observed amplitude, so at low water it shows
# water that is not there, and no gauge there can check an offset (#53).
# Haringvliet/Hollandsch Diep (behind the Haringvliet sluices): a lake with a
# damped tide (0.5 m range in the model) set by how the sluices are run, LAT
# meaningless there and NLLAT2018 clamped at NAP, no gauge. The three boxes
# take the whole sluice complex (where the surface blends sea and lake, so
# also its tidal outer harbour) and stop south of the tidal Spui; on the runs
# of 2026-12-23 12Z and 24 06Z no wet node with < 0.6 m range keeps a value in
# the Delta. Edges are matched with a margin (NO_SEPARATION_EDGE_DEG). Other lakes (Grevelingen,
# Volkerak, Veerse Meer, IJsselmeer) have no water level in the files.
NO_SEPARATION_EDGE_DEG = 1e-6
# BAL: waters whose charts are not known to be on BSCD2000, cut coarsely so
# that a cut takes some BSCD2000 water rather than leave other water in.
# Russia charts on the Baltic Height System 1977 (Kronstadt; the gauge there
# reports BHS77), and the move to BSCD2000 of Lithuania's charts (the Baltic
# states' old chart datum was the Kronstadt level) and of Germany's is not
# confirmed (checked 2026-12-25). The maritime boundaries are not straight
# lines, so each box reaches well past them into the neighbour's water. Norwegian water in bal_kattegat north of the Hvaler islands
# keeps its value: its charts are on LAT, below BSCD2000 there, so a level
# above BSCD2000 reads less water than one above LAT.
_BAL_NO_SEPARATION = {
    "bal_gulf_of_finland": [
        {"name": "Russian waters east of Finland (Vyborg Bay)", "min_lat": 60.35, "max_lat": 90.0,
         "min_lon": 27.75, "max_lon": 180.0},
        {"name": "Russian waters of the mid and eastern gulf (Gogland, Neva Bay)", "min_lat": 59.75,
         "max_lat": 60.35, "min_lon": 26.4, "max_lon": 180.0},
        {"name": "Russian Narva Bay", "min_lat": -90.0, "max_lat": 59.75, "min_lon": 27.9, "max_lon": 180.0},
        # The Estonia-Russia line comes down to about 59.64 N off Bolshoy Tyuters and Kurgalsky:
        # cut the strip north of the Estonian coast's offing too.
        {"name": "Russian waters off Bolshoy Tyuters and Kurgalsky", "min_lat": 59.6, "max_lat": 59.75,
         "min_lon": 26.6, "max_lon": 180.0},
    ],
    "bal_poland_lithuania": [
        {"name": "Kaliningrad and Lithuanian coast", "min_lat": -90.0, "max_lat": 90.0,
         "min_lon": 19.6, "max_lon": 180.0},
        {"name": "Russian part of the Gulf of Gdansk and its offing", "min_lat": 54.45, "max_lat": 90.0,
         "min_lon": 18.9, "max_lon": 180.0},
        {"name": "German Pomeranian Bay and Adlergrund", "min_lat": 54.15, "max_lat": 55.0,
         "min_lon": -180.0, "max_lon": 14.6},
        # German territorial sea off Usedom, next to the Swinoujscie approach (cuts that too)
        {"name": "German waters north of Usedom", "min_lat": -90.0, "max_lat": 54.15,
         "min_lon": -180.0, "max_lon": 14.35},
    ],
    "bal_hano_bornholm": [
        {"name": "German Adlergrund", "min_lat": 54.15, "max_lat": 55.0, "min_lon": -180.0, "max_lon": 14.6},
    ],
    "bal_riga_estonia": [
        {"name": "Lithuanian coast", "min_lat": -90.0, "max_lat": 56.15, "min_lon": -180.0, "max_lon": 180.0},
    ],
}
NO_SEPARATION = {
    "dcsm_wadden": [{"name": "inner Ems/Dollard", "min_lon": 6.98, "max_lon": 90.0,
                     "min_lat": -90.0, "max_lat": 53.40}],
    "dcsm_delta": [{"name": "Haringvliet sluices", "min_lat": 51.69, "max_lat": 51.852,
                    "min_lon": 4.035, "max_lon": 4.068},
                   {"name": "Haringvliet", "min_lat": 51.69, "max_lat": 51.845, "min_lon": 4.05, "max_lon": 4.34},
                   {"name": "Hollandsch Diep", "min_lat": 51.69, "max_lat": 51.82, "min_lon": 4.34, "max_lon": 4.43}],
    **_BAL_NO_SEPARATION,
}
# A gauge-offset table holds this long after its window's end, then the
# region fails until it is refitted. BAL: post-glacial land uplift lowers the
# sea against BSCD2000 (fixed to the land at epoch 2000) by up to ~7 mm a
# year in the Bothnian Bay, which the model level does not have, so an old
# offset drifts towards too much water. From the middle of the window to 18
# months after its end that is up to ~1.5 cm, all of it in the lowest month
# of the year, well within validate_datum.BIAS_MAX (in other months the
# lowest-month offsets leave a further 2-6 cm). Refit yearly.
OFFSETS_MAX_AGE_DAYS = {"cmems_bal": 548}
# Inverse distance: the IDW_K nearest gauges, weight 1 / max(d, IDW_FLOOR_M)^2
# (as the DCSM height grids, scripts/DCSM-FM/dcsm_heights.py).
IDW_K = 4
IDW_FLOOR_M = 1000.0
# 1 cm steps over the +-20 m a separation can span.
SEP_BITS_PER_VALUE = 12
# A separation has no time. A fixed reference date makes a rebuild from the
# same inputs byte for byte the same, so the hashes in datum_separation.json
# stay valid until an input changes.
REFERENCE_DATE = 20260101
USER_AGENT = "signalk-router-data (https://github.com/marcelrv/signalk-router-data)"

_CMEMS_BUCKETS = "https://s3.waw3-1.cloudferro.com"
# The mean dynamic topography in each CMEMS model's static files, pinned to a
# dataset version (`<dataset>_<version>/` in the public native bucket). The
# water level's own dataset must be on that same version: check_versions()
# fails a run once CMEMS publishes a newer one of either.
CMEMS_MDT = {
    "cmems_ibi": {"bucket": "mdl-native-10", "product": "IBI_ANALYSISFORECAST_PHY_005_001",
                  "static": "cmems_mod_ibi_phy_anfc_0.027deg-3D_static", "version": "202411",
                  "file": "IBI-MFC_005_001_mdt.nc", "water_level": cmems_ibi.DATASET_ID},
    "cmems_nws": {"bucket": "mdl-native-13", "product": "NWSHELF_ANALYSISFORECAST_PHY_004_013",
                  "static": "cmems_mod_nws_phy_anfc_1.5km_static", "version": "202511",
                  "file": "NWS-MFC_004_013_mdt.nc", "water_level": cmems_nws.WL_DATASET_ID},
}


# Model means in place of the MDT (#52): the source's level about mean sea
# level is its level minus its own mean over whole months of the product's
# analysis monthly means (24 months: two seasonal cycles, so the season
# cancels). Each month is pinned by file name and sha256, so the mean and the
# grids built from it are the same bytes on every rebuild. Should CMEMS reissue
# a month under a new name (the bulletin date is in it), the download fails
# and the run stops: no grid changes until the pin is updated. CMEMS MED: its
# `zos` lies about 0.37 m below its static MDT in every month from Nov 2023 to
# Nov 2026 and in every sub-basin, in both model versions of that span
# (MFSeas10, v202511, and MFSeas11, v202611; a new version needs a new check), and the Shom gauges on chart datum (ZH)
# agree with zos minus its own mean, not with zos minus the MDT.
CMEMS_MEAN = {
    "cmems_med": {
        "bucket": "mdl-native-12", "product": "MEDSEA_ANALYSISFORECAST_PHY_006_013",
        "dataset": "cmems_mod_med_phy-ssh_anfc_4.2km_P1M-m", "version": "202611",
        "variable": "zos", "water_level": cmems_med.WL_DATASET_ID,
        "months": [
            ("20241101_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "8b8b9df4c2c4d828b98068662783d462377d88c56885dc4a9723f96f32273f27"),
            ("20241201_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "b539858420a0a275a5c5d9f9e258408cad26b760e14d1b5ec2163788a1023187"),
            ("20250101_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "ac5e51844654b2df70a743095ff82ccdc100e116c09702a05e0920fe5a292e2d"),
            ("20250201_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "7ada9b0c1963d9e46bf59ff217323c391ddc8bb04227ca4b79b8945b9ff695df"),
            ("20250301_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "74e4ea8a840b7afa26218518721952babf01676830f80e551d0a097c9736b2ad"),
            ("20250401_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "db38b13d63f673899fbc48cb04ca86f782b53527c5bd9cc56981db1e4ddc3f67"),
            ("20250501_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "b3a4855420947b31f68e5f1796b7a98aaf703667129a85938c71a08ddb0b55cd"),
            ("20250601_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "35996396981f0d7c9a6b71b69076f82f1c5fc647c26669f1c9ecbc18d1f032ec"),
            ("20250701_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "f614616c64a34411e1d52003839e1497ddfe0ff886678d2e08071446259e12c2"),
            ("20250801_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "09f40d109c1f16173e61190912d63359ea7de1f2bd64496e95481becc877639e"),
            ("20250901_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "23c4d471b8d0b5f8bf585304af8ec365f1a77ba2f7bf0effc389d8e4a471a500"),
            ("20251001_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "cf801318894bb600812d428bf60a39c4b7037ffa7085c3f4d87f5bd70cf1a5aa"),
            ("20251101_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "bc372447c01d7f4be9c809db367dab9578166c410b93e4018551b127aecc5a2e"),
            ("20251201_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "6be6413770ac5b8de5459e9f1514201426b12ae2231a58972fa4020144aecd43"),
            ("20260101_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "8b2a22c5f341eb526288fe6c34427265fd7a2cef288c716479db38fe825e23c8"),
            ("20260201_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "1b7ff726aaf82a1eb2cc21983afab8ef792ffde120780fef6227e7562ca92bc8"),
            ("20260301_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "d5009238257db80abdab77640d0ad180ac30c133a9b30adb842047685d01d454"),
            ("20260401_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "b620c8c890119960bd928832b4c2404134fac02757dfc8cbf4b40fbfa7d331b2"),
            ("20260501_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "ea2b2f3d7020198891864d451a47a45c9c7ae2d69d041e7ede491b7280a208d0"),
            ("20260601_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "556e9523b8a647ca14735ba0f4b6fe94ab9fc4597786a6ba5ed2becc87b4bb73"),
            ("20260701_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "98cb48802c3a592a88c88f64f49d65e7026319972cbf1a9dea9a78802529b3de"),
            ("20260801_m-CMCC--ASLV-MFSeas11-MEDATL-b20260929_an-sv12.00.nc",
             "039607edb823d20f83eb96ee7f79f9fb84fbec9575fb94e116ad9c6d51deed2f"),
            ("20260901_m-CMCC--ASLV-MFSeas11-MEDATL-b20261013_an-sv12.00.nc",
             "f33d677f50752d990dd58f37071485c9022ea3a92357b8a796c23cc855d21a1e"),
            ("20261001_m-CMCC--ASLV-MFSeas11-MEDATL-b20261110_an-sv12.00.nc",
             "7581c43e59d98a632a5e410a5ba8673947febf55294581aee281451c44d3887c"),
        ],
    },
}
# CMEMS water levels whose separation is a gauge-offset surface alone
# (GAUGE_OFFSETS, no MDT or mean): the pin only binds the offsets to the model
# version they were fitted on, so check_versions() stops a run once CMEMS
# publishes a newer version of the water-level dataset. `variable` is the
# water level in the dataset (validate_datum.Cmems reads it).
CMEMS_WL = {
    "cmems_bal": {"bucket": "mdl-native-11", "product": "BALTICSEA_ANALYSISFORECAST_PHY_003_006",
                  "version": "202611", "variable": cmems_bal.WL_VARIABLE,
                  "water_level": cmems_bal.DATASET_ID},
}
# Regions of a source that get a grid when not all of them do: those whose
# grid passed the gauge check (#52). The others have no gauge on a known chart
# datum (#85). Sources not listed here get a grid for every region.
ONLY_REGIONS = {
    "cmems_med": {"med_alboran", "med_balearics_costa", "med_gulf_lion", "med_tyrrhenian"},
}


def cmems_pins():
    """Every CMEMS pin: source id -> product, water-level dataset and version."""
    return {**CMEMS_MDT, **CMEMS_MEAN, **CMEMS_WL}


def cmems_pin(source_id):
    """The CMEMS pin of a source: product, water-level dataset and version."""
    return cmems_pins()[source_id]


def mean_url(m, name):
    return (f"{_CMEMS_BUCKETS}/{m['bucket']}/native/{m['product']}/"
            f"{m['dataset']}_{m['version']}/{name[:4]}/{name}")


def mean_ref(m):
    """What the manifest records of a model mean: the dataset, the months and
    one hash over the pinned (name, sha256) pairs."""
    pins = "".join(f"{name} {sha}\n" for name, sha in m["months"])
    return {"dataset": f"{m['dataset']}_{m['version']}", "variable": m["variable"],
            "first_month": m["months"][0][0][:6], "last_month": m["months"][-1][0][:6],
            "months": len(m["months"]), "sha256": hashlib.sha256(pins.encode()).hexdigest()}


def mdt_url(m):
    return (f"{_CMEMS_BUCKETS}/{m['bucket']}/native/{m['product']}/"
            f"{m['static']}_{m['version']}/{m['file']}")


# Model means made by a script of this repository (not CMEMS files): currents
# source id -> (pin file beside this script, layer of the surface the grid is
# clipped to). The pin names the mean file, its sha256, window and the model
# grid it was made on.
NATIVE_MEANS = {"norkyst": ("norkyst_mean.json", "norway")}
# model_fingerprint of the live model dataset, compared with the pin on every build.
NATIVE_MEAN_LIVE_GRID = {"norkyst": lambda: norkyst.live_model_fingerprint()}
# A model mean counts this long after the end of its window: the build refuses
# it, and the catalog drops `datum_validated` (datum_separation.is_validated).
MEAN_MAX_AGE_DAYS = {"norkyst": 548}
# Taken off the separation (towards less water). NorKyst: the gauge check
# (2026-12-25) gave a bias of 0.00 m at Oslo in Nov-Dec but +0.07 m in May and
# +0.04 m in August (the model's seasonal cycle and Kartverket's 1996-2014
# MSL epoch), against validate_datum.BIAS_MAX = +0.10; with 0.05 m the worst
# month is +0.03 m (Oslo, May 2026).
NATIVE_MEAN_MARGIN_M = {"norkyst": 0.05}


# (Collector module, its currents source id, URL of the mean dynamic topography
# in its model's static files; None: its water level is already about mean
# sea level, or the source takes a model mean from CMEMS_MEAN).
SOURCES = [
    (cmems_bal, "cmems_bal", None),  # gauge offsets to BSCD2000, GAUGE_OFFSETS
    (cmems_ibi, "cmems_ibi", mdt_url(CMEMS_MDT["cmems_ibi"])),
    (cmems_med, "cmems_med", None),  # model mean, CMEMS_MEAN
    (cmems_nws, "cmems_nws", mdt_url(CMEMS_MDT["cmems_nws"])),
    (noaa_stofs, "noaa_stofs", None),
    (norkyst, "norkyst", None),  # model mean of zeta, NATIVE_MEANS
    (rws_dcsm, "rws_dcsm", None),
]


def version_problems(m, prefixes):
    """Why the pinned MDT or model mean may not match the water level, from
    the bucket's `native/<product>/<dataset>_<version>/` prefixes; empty when
    it does."""
    versions = {}
    for p in prefixes:
        name = p.rstrip("/").rsplit("/", 1)[-1]
        dataset, _, version = name.rpartition("_")
        if version.isdigit():
            versions.setdefault(dataset, []).append(version)
    problems = []
    pinned = m.get("static") or m.get("dataset")  # the MDT's static dataset, the mean's, or none
    if pinned:
        newest_pinned = max(versions.get(pinned, []), default=None)
        if newest_pinned != m["version"]:
            problems.append(f"{pinned}: pinned {m['version']}, newest {newest_pinned}")
    newest_wl = max(versions.get(m["water_level"], []), default=None)
    if newest_wl != m["version"]:
        problems.append(f"{m['water_level']}: newest {newest_wl}, pinned to {m['version']}")
    return problems


def check_versions(source_ids=None):
    """Problems of the CMEMS MDT and model-mean pins of `source_ids` (default: all) against the
    datasets CMEMS lists now."""
    problems = []
    for source_id, m in cmems_pins().items():
        if source_ids is not None and source_id not in source_ids:
            continue
        url = f"{_CMEMS_BUCKETS}/{m['bucket']}/?prefix=native/{m['product']}/&delimiter=/"
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=60) as resp:
            listing = resp.read().decode()
        prefixes = re.findall(r"<Prefix>([^<]*)</Prefix>", listing)
        problems += [f"{source_id}: {p}" for p in version_problems(m, prefixes)]
    return problems


def target_of(source_id):
    """(to_datum, datum_method) of a source's gauge-offset grids."""
    return GAUGE_OFFSET_TARGETS.get(source_id, (TO_DATUM, "official_grid"))


def sep_filename(rid, from_datum, sha256, to_datum=TO_DATUM):
    """The grid's file name carries its hash, so a rebuilt grid is a new file and
    an index that lists the old one can still download what it lists."""
    return f"{rid}_sep_{DATUM_TAGS[from_datum]}_{DATUM_TAGS[to_datum]}_{sha256[:HASH_CHARS]}.grb2"


def download(url, path, attempts=3, wait_s=10):
    """url to path; a failed try is repeated (a monthly run fetches 24 MED months
    one by one), but not an HTTP error that will not go away (404, 403, ...)."""
    for k in range(attempts):
        try:
            return _download_once(url, path)
        except urllib.error.HTTPError as e:
            if not (e.code in (408, 429) or e.code >= 500) or k == attempts - 1:
                raise
        except (OSError, http.client.HTTPException):  # also a body cut short
            if k == attempts - 1:
                raise
        time.sleep(wait_s * (k + 1))


def _download_once(url, path):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=300) as resp, open(path, "wb") as f:
        got = 0
        while chunk := resp.read(1 << 20):
            f.write(chunk)
            got += len(chunk)
        size = resp.headers.get("Content-Length")
        if size is not None and got != int(size):
            raise http.client.IncompleteRead(b"", int(size) - got)


def read_grid(path):
    """Grid of the first message of a GRIB2 file, its node positions and wet cells."""
    with open(path, "rb") as f:
        gid = eccodes.codes_grib_new_from_file(f)
        if gid is None:
            raise ValueError(f"{path}: no GRIB message")
        try:
            def get(key):
                return eccodes.codes_get(gid, key)
            if get("jScansPositively") != 1 or get("iScansNegatively") != 0:
                raise ValueError(f"{path}: expected rows south to north, west to east")
            ni, nj = get("Ni"), get("Nj")
            grid = {
                "lat0": get("latitudeOfFirstGridPointInDegrees"),
                "lon0": get("longitudeOfFirstGridPointInDegrees"),
                "inc_lat": get("jDirectionIncrementInDegrees"),
                "inc_lon": get("iDirectionIncrementInDegrees"),
                "ni": ni,
                "nj": nj,
            }
            lats = eccodes.codes_get_array(gid, "latitudes").reshape(nj, ni)
            lons = eccodes.codes_get_array(gid, "longitudes").reshape(nj, ni)
            values = eccodes.codes_get_values(gid).reshape(nj, ni)
            missing = get("missingValue")
            wet = values != missing if get("bitmapPresent") else np.ones((nj, ni), bool)
        finally:
            eccodes.codes_release(gid)
    lons = np.where(lons > 180, lons - 360, lons)
    return grid, lats, lons, wet


def model_mean(m, work_dir):
    """Path of a NetCDF with the mean of the pinned months of `m` (variable
    `mdt`, so mdt_at reads it as it reads an MDT). A cell without a value in
    any month gets none. Each file must have its pinned sha256 and the grid of
    the first. Months weigh alike, not by their days (a few mm): changing that
    would change the grids' bytes."""
    total, lat, lon = None, None, None
    for name, sha in m["months"]:
        path = os.path.join(work_dir, name)
        download(mean_url(m, name), path)
        with open(path, "rb") as f:
            got = hashlib.sha256(f.read()).hexdigest()
        if got != sha:
            raise ValueError(f"{name}: sha256 {got}, pinned {sha}")
        with xr.open_dataset(path) as ds:
            v = ds[m["variable"]].squeeze().values.astype(np.float64)
            la, lo = ds["latitude"].values, ds["longitude"].values
        os.remove(path)
        if total is None:
            total, lat, lon = np.zeros_like(v), la, lo
        elif not (np.array_equal(la, lat) and np.array_equal(lo, lon)):
            raise ValueError(f"{name}: grid differs from {m['months'][0][0]}")
        total += v  # NaN in any month stays NaN
    out = os.path.join(work_dir, f"mean_{m['dataset']}_{m['version']}.nc")
    xr.Dataset({"mdt": (("latitude", "longitude"), total / len(m["months"]))},
               coords={"latitude": lat, "longitude": lon}).to_netcdf(out)
    return out


def native_mean_pin(source_id):
    """(surface layer, pin path, parsed pin) of a source's model mean."""
    name, layer = NATIVE_MEANS[source_id]
    path = os.path.join(HERE, name)
    with open(path) as f:
        return layer, path, json.load(f)


def mean_too_old(source_id, pin, now=None):
    """Why a source's pinned model mean is too old to build from, else None."""
    limit = MEAN_MAX_AGE_DAYS.get(source_id)
    if limit is None:
        return None
    end = datetime.fromisoformat(pin["end"])
    age = ((now or datetime.now(timezone.utc)) - end).days
    if age > limit:
        return f"model mean window ended {end:%Y-%m-%d}, {age} days ago (limit {limit}): recompute it"
    return None


def load_native_mean(pin, work_dir):
    """The pinned mean file (norkyst_mean.py output) as a dict of arrays, after
    checking its sha256 and that it is the window and grid the pin names. The
    file is a path in the repository, or downloaded when the pin gives a URL."""
    where = pin["file"]
    if where.startswith("https://"):
        path = os.path.join(work_dir, os.path.basename(where))
        download(where, path)
    else:
        path = os.path.join(HERE, "..", "..", where)
    with open(path, "rb") as f:
        got = hashlib.sha256(f.read()).hexdigest()
    if got != pin["sha256"]:
        raise ValueError(f"{where}: sha256 {got}, pinned {pin['sha256']}")
    with np.load(path) as z:
        data = {k: z[k] for k in z.files}
    for key in ("start", "end", "grid_sha256", "model_fingerprint"):
        if key == "model_fingerprint" and key not in data:  # a mean file from before the field
            continue
        if str(data[key]) != str(pin[key]):
            raise ValueError(f"{where}: {key} {data[key]}, pinned {pin[key]}")
    return data


def native_mean_at(data, rid, grid, nodata_mm=-32768):
    """The region's mean (metres) at each node of its water-level grid, NaN where
    it has none. The mean file must have been made on that same grid."""
    try:
        values, g = data[f"{rid}__mean_mm"], data[f"{rid}__grid"]
    except KeyError:
        raise ValueError(f"{rid}: not in the model mean file") from None
    want = [grid["lat0"], grid["lon0"], grid["inc_lat"], grid["inc_lon"], grid["ni"], grid["nj"]]
    if not np.allclose(g, want, rtol=0, atol=1e-6) or values.shape != (grid["nj"], grid["ni"]):
        raise ValueError(f"{rid}: the model mean is on grid {g.tolist()}, the water level on {want}")
    return np.where(values == nodata_mm, np.nan, values.astype(np.float64) / 1000.0)


def mean_pin_ref(source_id, pin, layer):
    """What the manifest records of a pinned model mean. `max_age_days` is how
    long after `window_end` the catalog counts the grid as validated."""
    ref = {"file": os.path.basename(pin["file"]), "sha256": pin["sha256"],
           "window_start": pin["start"], "window_end": pin["end"],
           "grid_sha256": pin["grid_sha256"], "surface_layer": layer}
    if "model_fingerprint" in pin:
        ref["model_fingerprint"] = pin["model_fingerprint"]
    if source_id in MEAN_MAX_AGE_DAYS:
        ref["max_age_days"] = MEAN_MAX_AGE_DAYS[source_id]
    if source_id in NATIVE_MEAN_MARGIN_M:
        ref["margin_m"] = NATIVE_MEAN_MARGIN_M[source_id]
    return ref


def mdt_at(mdt_path, lats, lons):
    """The model's mean dynamic topography (or model mean) at each node: the
    value of the cell the node falls in (the water-level grids are the model's
    own grid, or a regular subset of it), NaN on the model's land."""
    with xr.open_dataset(mdt_path) as ds:
        mdt = ds["mdt"].squeeze()
        la = mdt["latitude"].values
        lo = mdt["longitude"].values
        values = mdt.values.astype(np.float64)
    if la[0] > la[-1]:
        la, values = la[::-1], values[::-1]
    if lo[0] > lo[-1]:
        lo, values = lo[::-1], values[:, ::-1]

    def nearest(axis, q):
        i = np.clip(np.searchsorted(axis, q), 1, len(axis) - 1)
        return np.where(np.abs(q - axis[i - 1]) <= np.abs(axis[i] - q), i - 1, i)

    j = nearest(la, lats)
    i = nearest(lo, lons)
    half_lat = abs(la[1] - la[0])
    half_lon = abs(lo[1] - lo[0])
    inside = (np.abs(la[j] - lats) <= half_lat) & (np.abs(lo[i] - lons) <= half_lon)
    return np.where(inside, values[j, i], np.nan)


def separation_grid(lats, lons, surface, mdt=None):
    """level_lat = level_from + separation, NaN where it is not known."""
    sep = msl_lat_surface.separation(surface, lats, lons)
    if mdt is not None:
        sep = sep - mdt
    return sep


def local_xy(lats, lons, lat0):
    """Metres east and north of (lat0, 0) on a local equirectangular plane."""
    k = 111_195.0
    return (np.asarray(lons, float) * k * np.cos(np.radians(lat0)), np.asarray(lats, float) * k)


def idw(gx, gy, values, qx, qy, k=IDW_K, floor_m=IDW_FLOOR_M):
    """Inverse-distance mean of `values` at the points (gx, gy), at (qx, qy)."""
    gx, gy, v = (np.asarray(a, float) for a in (gx, gy, values))
    qx, qy = np.asarray(qx, float).ravel(), np.asarray(qy, float).ravel()
    k = min(k, v.size)
    out = np.empty(qx.size)
    for a in range(0, qx.size, 65536):
        d = np.hypot(qx[a:a + 65536, None] - gx[None], qy[a:a + 65536, None] - gy[None])
        near = np.argpartition(d, k - 1, axis=1)[:, :k]
        w = 1.0 / np.maximum(np.take_along_axis(d, near, axis=1), floor_m) ** 2
        out[a:a + 65536] = (w * v[near]).sum(axis=1) / w.sum(axis=1)
    return out


def offsets_table(source_id):
    """(surface layer, path, parsed) of a source's gauge-offset table."""
    layer, name = GAUGE_OFFSETS[source_id]
    path = os.path.join(HERE, name)
    with open(path) as f:
        return layer, path, json.load(f)


def outside_no_separation(rid, lats, lons):
    """True at the nodes outside the region's NO_SEPARATION boxes."""
    keep = np.ones(np.shape(lats), bool)
    e = NO_SEPARATION_EDGE_DEG  # edges inclusive, with a margin: eccodes gives 4.05 as 4.04999999995
    for b in NO_SEPARATION.get(rid, []):
        keep &= ~((lats >= b["min_lat"] - e) & (lats <= b["max_lat"] + e)
                  & (lons >= b["min_lon"] - e) & (lons <= b["max_lon"] + e))
    return keep


def table_too_old(source_id, table, now=None):
    """Why a source's gauge-offset table is too old to build from, else None."""
    limit = OFFSETS_MAX_AGE_DAYS.get(source_id)
    if limit is None:
        return None
    end = datetime.fromisoformat(table["window"]["end"])
    age = ((now or datetime.now(timezone.utc)) - end).days
    if age > limit:
        return f"offsets window ended {end:%Y-%m-%d}, {age} days ago (limit {limit}): refit them"
    return None


def gauge_offset_grid(lats, lons, surface, layer, table, rid):
    """Separation = surface layer (where it is the first with a value) plus the
    region's gauge offsets spread by inverse distance; NaN elsewhere."""
    gauges = table["regions"][rid]["gauges"]
    if len(gauges) < MIN_OFFSET_GAUGES:
        raise ValueError(f"{rid}: {len(gauges)} gauge offsets, need at least {MIN_OFFSET_GAUGES}")
    sep = np.full(lats.shape, np.nan)
    inside = msl_lat_surface.source_names(surface, lats.ravel(), lons.ravel()).reshape(lats.shape) == layer
    inside &= outside_no_separation(rid, lats, lons)
    base = msl_lat_surface.separation(surface, lats[inside], lons[inside])
    lat0 = float(np.mean([g["lat"] for g in gauges]))
    gx, gy = local_xy([g["lat"] for g in gauges], [g["lon"] for g in gauges], lat0)
    qx, qy = local_xy(lats[inside], lons[inside], lat0)
    sep[inside] = base + idw(gx, gy, [g["offset_m"] for g in gauges], qx, qy)
    return sep


def gauge_only_grid(lats, lons, table, rid):
    """Separation = the table's gauge offsets (all of them, on one projection
    for the whole table, so regions that overlap agree node for node) spread by inverse distance at every node
    outside the region's NO_SEPARATION boxes, NaN inside them; the region
    needs MIN_OFFSET_GAUGES gauges of its own in the table."""
    gauges = table["gauges"]
    own = sum(1 for g in gauges if rid in g.get("regions", []))
    if own < MIN_OFFSET_GAUGES:
        raise ValueError(f"{rid}: {own} gauge offsets in the region, need at least {MIN_OFFSET_GAUGES}")
    lat0 = float(np.mean([g["lat"] for g in gauges]))  # the table's, not the region's
    gx, gy = local_xy([g["lat"] for g in gauges], [g["lon"] for g in gauges], lat0)
    qx, qy = local_xy(lats, lons, lat0)
    sep = idw(gx, gy, [g["offset_m"] for g in gauges], qx, qy).reshape(lats.shape)
    return np.where(outside_no_separation(rid, lats, lons), sep, np.nan)


def write_grid(path, grid, sep):
    # Every node with a value, not only those wet in the water-level file
    # read: a node that dries now and then (STOFS wets and dries its mesh)
    # keeps its separation, and the grid does not change from run to run.
    valid = np.isfinite(sep)
    encode_scalar_grib2(
        grid["lat0"], grid["lon0"], grid["inc_lat"], grid["inc_lon"], grid["ni"], grid["nj"],
        [np.where(valid, sep, 0.0)], [valid], [0], REFERENCE_DATE, 0, path,
        category=CATEGORY_SURFACE_PROPERTIES, parameter=PARAM_SEA_LEVEL_DEVIATION,
        bits_per_value=SEP_BITS_PER_VALUE)
    return valid


def regions_to_do(only=None):
    """(module, source id, mdt_url, region_id, region config) per region with a water level."""
    for module, source_id, mdt_url in SOURCES:
        for rid, r in module.REGIONS.items():
            if only and rid not in only:
                continue
            if r.get("waterlevel", True) is False:
                continue
            if source_id in ONLY_REGIONS and rid not in ONLY_REGIONS[source_id]:
                print(f"  {rid}: not in ONLY_REGIONS, skipped", file=sys.stderr)
                continue
            datum = r.get("vertical_datum")
            known = datum == "msl" or (datum == "model_native" and (
                mdt_url is not None or source_id in GAUGE_OFFSETS or source_id in CMEMS_MEAN
                or source_id in NATIVE_MEANS))
            if not known:
                print(f"  {rid}: no separation from {datum!r}, skipped", file=sys.stderr)
                continue
            yield module, source_id, mdt_url, rid, r


def build_region(module, source_id, mdt_url, rid, r, surface, out_dir, work_dir, mdt_cache):
    datum = r["vertical_datum"]
    wl_name = wl_filename(rid, datum)
    wl_path = os.path.join(work_dir, wl_name)
    download(f"{module.GITHUB_RELEASE_BASE}/{wl_name}", wl_path)
    grid, lats, lons, wet = read_grid(wl_path)

    mdt = None
    extra = {"datum_method": DATUM_METHOD, "mdt": mdt_url}
    if datum == "model_native" and source_id in CMEMS_MEAN:
        m = CMEMS_MEAN[source_id]
        if source_id not in mdt_cache:
            try:
                mdt_cache[source_id] = model_mean(m, work_dir)
            except Exception as e:  # noqa: BLE001 - the source's other regions fail alike, without refetching
                mdt_cache[source_id] = e
        if isinstance(mdt_cache[source_id], Exception):
            raise mdt_cache[source_id]
        mdt = mdt_at(mdt_cache[source_id], lats, lons)
        extra = {"datum_method": DATUM_METHOD, "mdt": None, "model_mean": mean_ref(m)}
    elif datum == "model_native" and source_id in NATIVE_MEANS:
        layer, _, pin = native_mean_pin(source_id)
        old = mean_too_old(source_id, pin)
        if old:
            raise ValueError(old)
        if source_id not in mdt_cache:
            try:
                mdt_cache[source_id] = load_native_mean(pin, work_dir)
            except Exception as e:  # noqa: BLE001 - the source's other regions fail alike
                mdt_cache[source_id] = e
        if isinstance(mdt_cache[source_id], Exception):
            raise mdt_cache[source_id]
        # The model's grid and sea mask must still be those the mean was made
        # on: a change in place moves the model's levels, not the pinned mean.
        live_key = f"{source_id}:live_grid"
        if live_key not in mdt_cache:
            try:
                live = NATIVE_MEAN_LIVE_GRID[source_id]()
                mdt_cache[live_key] = None if live == pin["model_fingerprint"] else ValueError(
                    f"{source_id}: the model grid or sea mask is now {live[:12]}, the pinned mean was made on "
                    f"{pin['model_fingerprint'][:12]}: recompute the mean")
            except Exception as e:  # noqa: BLE001
                mdt_cache[live_key] = e
        if mdt_cache[live_key] is not None:
            raise mdt_cache[live_key]
        mdt = native_mean_at(mdt_cache[source_id], rid, grid)
        extra = {"datum_method": "official_grid", "mdt": None,
                 "model_mean": mean_pin_ref(source_id, pin, layer)}
    elif datum == "model_native" and source_id not in GAUGE_OFFSETS:
        if mdt_url not in mdt_cache:
            path = os.path.join(work_dir, f"mdt_{len(mdt_cache)}.nc")
            download(mdt_url, path)
            mdt_cache[mdt_url] = path
        mdt = mdt_at(mdt_cache[mdt_url], lats, lons)

    min_coverage = MIN_COVERAGE
    to_datum = TO_DATUM
    if source_id in GAUGE_OFFSETS:
        layer, table_path, table = offsets_table(source_id)
        to_datum, method = target_of(source_id)
        old = table_too_old(source_id, table)
        if old:
            raise ValueError(old)
        if layer is None:
            sep = gauge_only_grid(lats, lons, table, rid)
            wet = wet & outside_no_separation(rid, lats, lons)  # coverage of the water it is meant for
        else:
            sep = gauge_offset_grid(lats, lons, surface, layer, table, rid)
            min_coverage = MIN_COVERAGE_CLIPPED
        with open(table_path, "rb") as f:
            table_sha = hashlib.sha256(f.read()).hexdigest()
        extra = {"datum_method": method, "mdt": None,
                 "gauge_offsets": {"file": os.path.basename(table_path), "sha256": table_sha}}
        if source_id in OFFSETS_MAX_AGE_DAYS:  # the catalog's validated status lapses with the table
            extra["gauge_offsets"]["window_end"] = table["window"]["end"]
    elif source_id in NATIVE_MEANS:
        layer = NATIVE_MEANS[source_id][1]
        sep = separation_grid(lats, lons, surface, mdt) - NATIVE_MEAN_MARGIN_M.get(source_id, 0.0)
        names = msl_lat_surface.source_names(surface, lats.ravel(), lons.ravel()).reshape(lats.shape)
        sep = np.where(names == layer, sep, np.nan)
        min_coverage = MIN_COVERAGE_REGION.get(rid, MIN_COVERAGE_CLIPPED)
    else:
        sep = separation_grid(lats, lons, surface, mdt)
    covered = int((np.isfinite(sep) & wet).sum())
    n_wet = int(wet.sum())
    if n_wet == 0 or covered / n_wet < min_coverage:
        raise ValueError(f"separation known at {covered} of {n_wet} wet cells "
                         f"(needs {100 * min_coverage:.0f}%)")

    tmp = os.path.join(work_dir, f"{rid}.grb2")
    valid = write_grid(tmp, grid, sep)
    with open(tmp, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    name = sep_filename(rid, datum, sha, to_datum)
    path = os.path.join(out_dir, name)
    shutil.move(tmp, path)
    print(f"  {rid}: {name}, {covered}/{n_wet} wet cells, separation "
          f"{np.nanmin(sep[valid & wet]):.2f}..{np.nanmax(sep[valid & wet]):.2f} m", file=sys.stderr)
    return {
        "region_id": rid,
        "currents_source_id": source_id,
        "bounds": {"min_lat": round(float(lats.min()), 6), "max_lat": round(float(lats.max()), 6),
                   "min_lon": round(float(lons.min()), 6), "max_lon": round(float(lons.max()), 6)},
        "filename": name,
        "sha256": sha,
        "size_bytes": os.path.getsize(path),
        "from_datum": datum,
        "to_datum": to_datum,
        **extra,
    }


def compare(manifest, committed_path, only=None):
    """Differences between a rebuilt manifest and the committed one, for the
    regions in `only` (default: all)."""
    with open(committed_path) as f:
        committed = json.load(f)
    if only:
        committed["grids"] = [g for g in committed.get("grids", []) if g["region_id"] in only]

    def by_grid(grids):
        return {f"{g['region_id']} from {g['from_datum']}": g for g in grids}

    old, new = by_grid(committed.get("grids", [])), by_grid(manifest["grids"])
    diffs = [f"{key}: not in {committed_path}" for key in sorted(new.keys() - old.keys())]
    diffs += [f"{key}: listed in {committed_path} but not rebuilt"
              for key in sorted(old.keys() - new.keys())]
    diffs += [f"{key}: rebuilt as {new[key]['filename']}, listed as {old[key]['filename']}"
              for key in sorted(new.keys() & old.keys()) if new[key] != old[key]]
    if committed.get("surface_attribution") != manifest["surface_attribution"]:
        diffs.append("surface_attribution differs")
    return diffs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", default="/tmp/datum_separation")
    parser.add_argument("--regions", default=None, help="Comma-separated region ids (default: all); the list "
                             "written and --check then cover only these")
    parser.add_argument("--surface", default=DEFAULT_SURFACE, help="MSL-LAT surface (MSLLAT2)")
    parser.add_argument("--check", metavar="MANIFEST", default=None,
                        help="Exit 3 unless the rebuilt grids are those MANIFEST lists "
                             "(datum_separation.json)")
    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    only = set(args.regions.split(",")) if args.regions else None

    todo = list(regions_to_do(only))
    problems = check_versions({source_id for _, source_id, _, _, _ in todo
                               if source_id in cmems_pins()})
    for p in problems:
        print(f"  {p}", file=sys.stderr)
    if problems:
        print("A CMEMS dataset has a newer version than its pinned MDT, model mean or gauge "
              "offsets: check it and update CMEMS_MDT, CMEMS_MEAN (version and months) or "
              "CMEMS_WL (version, and refit the offsets).", file=sys.stderr)
        sys.exit(4)

    header, surface = msl_lat_surface.read(args.surface)
    entries, failed = [], []
    with tempfile.TemporaryDirectory() as work_dir:
        mdt_cache = {}
        for module, source_id, mdt_url, rid, r in todo:
            try:
                entries.append(build_region(module, source_id, mdt_url, rid, r, surface,
                                            args.output_dir, work_dir, mdt_cache))
            except Exception as e:  # noqa: BLE001
                print(f"  {rid}: no separation grid: {type(e).__name__}: {e}", file=sys.stderr)
                traceback.print_exc()
                failed.append(rid)

    manifest = {
        "surface_attribution": header["attribution"],
        "grids": sorted(entries, key=lambda g: g["region_id"]),
    }
    with open(os.path.join(args.output_dir, MANIFEST_NAME), "w") as f:
        json.dump(manifest, f, indent=1)
        f.write("\n")
    print(f"{len(entries)} separation grids, {len(failed)} failed"
          + (f": {', '.join(failed)}" if failed else ""), file=sys.stderr)
    if not entries:
        sys.exit(1)
    if failed:
        sys.exit(2)
    if args.check:
        diffs = compare(manifest, args.check, only)
        for d in diffs:
            print(f"  {d}", file=sys.stderr)
        if diffs:
            built = os.path.join(args.output_dir, MANIFEST_NAME)
            if only:
                print(f"The rebuilt grids differ from {args.check}: merge the entries of the "
                      f"selected regions from {built} into it, or run a full rebuild and "
                      f"replace it.", file=sys.stderr)
            else:
                print(f"The rebuilt grids differ from {args.check}: replace it with "
                      f"{built} in a commit.", file=sys.stderr)
            sys.exit(3)


if __name__ == "__main__":
    main()
