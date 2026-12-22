# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
"""noaa_astro against Schureman: the same reference values as the plugin's
test/astro.test.ts, so the two engines stay in step.

Run: pytest scripts/NOAA/tests
"""
import os
import sys
from datetime import datetime, timezone

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from noaa_astro import CONSTITUENTS, astronomical_args, equilibrium_arg, node_factors  # noqa: E402

# XTide/congen year tables in OpenCPN's HARMONICS_NO_US (Schureman 1958). Per
# constituent, one pair per year in REF_YEARS: V0 at 1 Jan 00:00 UTC + u (deg),
# and f, with u and f at mid-year (taken as 2 July 00:00 UTC).
REF_YEARS = [2000, 2026, 2030, 2037]
SCHUREMAN_REF = {
    "M2": [134.53, 1.0162, 66.36, 0.9674, 86.05, 1.0098, 18.65, 1.0188],
    "S2": [0.00, 1.0000, 0.00, 1.0000, 0.00, 1.0000, 0.00, 1.0000],
    "N2": [6.08, 1.0162, 59.67, 0.9674, 71.41, 1.0098, 76.83, 1.0188],
    "K2": [183.36, 0.8936, 208.93, 1.2815, 218.93, 0.9415, 185.98, 0.8751],
    "NU2": [39.44, 1.0162, 138.41, 0.9674, 184.69, 1.0098, 340.98, 1.0188],
    "MU2": [270.99, 1.0162, 131.72, 0.9674, 170.05, 1.0098, 39.15, 1.0188],
    "2N2": [237.63, 1.0162, 52.99, 0.9674, 56.77, 1.0098, 135.00, 1.0188],
    "L2": [83.71, 1.2402, 250.95, 1.3288, 275.50, 1.2309, 150.45, 0.8768],
    "T2": [2.97, 1.0000, 2.72, 1.0000, 2.76, 1.0000, 2.58, 1.0000],
    "R2": [177.03, 1.0000, 177.28, 1.0000, 177.24, 1.0000, 177.42, 1.0000],
    "LAMBDA2": [49.63, 1.0162, 174.31, 0.9674, 167.42, 1.0098, 236.33, 1.0188],
    "2SM2": [225.47, 1.0162, 293.64, 0.9674, 273.95, 1.0098, 341.35, 1.0188],
    "K1": [1.46, 0.9629, 14.26, 1.1031, 19.55, 0.9845, 2.72, 0.9541],
    "O1": [137.21, 0.9394, 50.65, 1.1668, 62.35, 0.9745, 20.01, 0.9250],
    "P1": [350.03, 1.0000, 349.33, 1.0000, 349.30, 1.0000, 349.00, 1.0000],
    "Q1": [8.76, 0.9394, 43.96, 1.1668, 47.71, 0.9745, 78.18, 0.9250],
    "S1": [180.00, 1.0000, 180.00, 1.0000, 180.00, 1.0000, 180.00, 1.0000],
    "J1": [125.78, 0.9532, 22.39, 1.1522, 38.34, 0.9854, 300.47, 0.9399],
    "2Q1": [240.31, 0.9394, 37.28, 1.1668, 33.07, 0.9745, 136.36, 0.9250],
    "RHO1": [42.12, 0.9394, 122.70, 1.1668, 160.99, 0.9745, 342.34, 0.9250],
    "MM": [128.45, 1.0550, 6.69, 0.8856, 14.64, 1.0323, 301.83, 1.0639],
    "MF": [40.12, 0.8680, 145.06, 1.4069, 141.35, 0.9401, 158.63, 0.8397],
    "SSA": [199.95, 1.0000, 201.33, 1.0000, 201.39, 1.0000, 201.99, 1.0000],
    "SA": [279.97, 1.0000, 280.67, 1.0000, 280.70, 1.0000, 281.00, 1.0000],
    "MSF": [225.47, 1.0162, 293.64, 0.9674, 273.95, 1.0098, 341.35, 1.0188],
    "M3": [21.80, 1.0245, 99.54, 0.9515, 309.08, 1.0147, 27.98, 1.0283],
    "MK3": [135.99, 0.9785, 80.62, 1.0671, 105.60, 0.9941, 21.37, 0.9720],
    "2MK3": [267.61, 0.9944, 118.46, 1.0323, 152.56, 1.0039, 34.59, 0.9902],
    "M4": [269.07, 1.0327, 132.72, 0.9358, 172.11, 1.0196, 37.31, 1.0379],
    "MS4": [134.53, 1.0162, 66.36, 0.9674, 86.05, 1.0098, 18.65, 1.0188],
    "MN4": [140.62, 1.0327, 126.03, 0.9358, 157.47, 1.0196, 95.48, 1.0379],
    "S4": [0.00, 1.0000, 0.00, 1.0000, 0.00, 1.0000, 0.00, 1.0000],
    "M6": [43.60, 1.0495, 199.08, 0.9052, 258.16, 1.0296, 55.96, 1.0573],
    "S6": [0.00, 1.0000, 0.00, 1.0000, 0.00, 1.0000, 0.00, 1.0000],
    "M8": [178.14, 1.0665, 265.43, 0.8757, 344.22, 1.0396, 74.61, 1.0772],
}


def ms(*args):
    return datetime(*args, tzinfo=timezone.utc).timestamp() * 1000.0


def angle_diff(a, b):
    return (a - b + 540.0) % 360.0 - 180.0


def test_every_constituent_matches_schureman():
    assert sorted(SCHUREMAN_REF) == sorted(CONSTITUENTS)
    for name, row in SCHUREMAN_REF.items():
        for k, year in enumerate(REF_YEARS):
            ref_arg, ref_f = row[2 * k], row[2 * k + 1]
            v0 = equilibrium_arg(astronomical_args(ms(year, 1, 1)), name)
            f, u = node_factors(astronomical_args(ms(year, 7, 2)), name)
            d = angle_diff(float(v0 + u), ref_arg)
            assert abs(d) < 0.3, f"{name} {year}: V0+u off by {d:.2f}°"
            assert abs(float(f) - ref_f) < 0.003, f"{name} {year}: f {float(f):.4f} vs {ref_f}"


def test_l2_follows_the_perigee():
    t = np.array([ms(2026, 1, 1) + d * 86400000.0 for d in range(0, 5 * 365, 30)])
    f_l2, _ = node_factors(astronomical_args(t), "L2")
    f_m2, _ = node_factors(astronomical_args(t), "M2")
    assert np.ptp(f_l2) > 0.4
    assert np.ptp(f_m2) < 0.1
