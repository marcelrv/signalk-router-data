# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
"""The DCSM-FM / NorKyst design matrix against the signalk-tidal-currents plugin.

Run: pytest scripts/DCSM-FM/tests
"""
import os
import sys
from datetime import datetime, timezone

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from check_plugin_parity import ROUNDING, constants_error  # noqa: E402
from dcsm_to_utcef import (CANDIDATES, choose_constituents, design_matrix,  # noqa: E402
                           equilibrium_ratios, solve_block)
from noaa_astro import CONSTITUENTS  # noqa: E402

# utcefSampleAt of signalk-tidal-currents 0.7.1 (EPS2, MKS2, MTM, MSQM and N4: the version
# after it; rounded to 1 mm/s by the plugin)
# for one constituent at a time: [u, v] with u = 1 m/s, g 0° and v = 1 m/s, g 90°.
TIMES = [(2026, 1, 15, 3), (2026, 7, 9, 17, 30), (2027, 3, 28, 8),
         (2028, 2, 29, 12), (2029, 10, 5, 21, 15), (2031, 6, 18, 1)]
PLUGIN = {
    "M2": [[-0.955, 0.139], [0.259, -0.932], [-0.213, 0.949], [-0.203, -0.96], [0.845, -0.535], [0.187, 1.004]],
    "S2": [[0, 1], [-0.966, 0.259], [-0.5, -0.866], [1, 0], [0.131, -0.991], [0.866, 0.5]],
    "N2": [[0.91, -0.322], [0.742, -0.621], [0.737, -0.634], [0.941, 0.28], [0.982, 0.194], [0.521, -0.878]],
    "K2": [[1.059, -0.757], [1.13, 0.604], [-0.168, -1.228], [1.033, -0.541], [0.828, -0.583], [-0.683, -0.526]],
    "NU2": [[0.102, 0.96], [0.951, 0.177], [-0.288, 0.929], [0.797, 0.573], [0.885, -0.467], [-0.072, -1.018]],
    "MU2": [[-0.287, -0.922], [0.684, 0.685], [0.785, -0.574], [-0.884, 0.426], [0.963, 0.27], [-0.616, 0.814]],
    "2N2": [[-0.83, 0.493], [0.963, -0.092], [-0.97, 0.068], [-0.695, 0.693], [0.578, 0.817], [-0.97, 0.318]],
    "L2": [[-1.225, 0.213], [0.468, 1.244], [0.208, 1.183], [0.712, -0.315], [0.015, 1.046], [0.811, 0.843]],
    "T2": [[0.194, 0.981], [0.944, -0.33], [-0.926, 0.376], [0.568, -0.823], [0.994, 0.107], [-0.677, -0.736]],
    "R2": [[0.194, -0.981], [-0.983, 0.186], [-0.789, 0.614], [-0.568, -0.823], [0.988, 0.154], [0.976, 0.218]],
    "LAMBDA2": [[0.176, 0.949], [0.906, 0.339], [0.137, -0.963], [0.496, -0.847], [-0.801, 0.6], [0.299, 0.976]],
    "EPS2": [[0.461, 0.848], [0.175, 0.952], [-0.973, -0.009], [0.048, -0.98], [0.512, 0.859], [1, -0.206]],
    "MKS2": [[0.87, 0.906], [-1.059, 0.645], [-0.689, 0.989], [-0.729, -0.882], [0.979, 0.263], [-0.045, -0.879]],
    "2SM2": [[0.955, 0.139], [0.69, 0.678], [0.928, 0.29], [-0.203, 0.96], [-0.678, -0.736], [0.963, -0.34]],
    "K1": [[0.341, 1.054], [-0.263, 1.071], [-0.825, -0.713], [-0.26, -1.036], [-0.307, -0.966], [-0.894, -0.31]],
    "O1": [[-0.176, 1.162], [-1.166, -0.004], [-0.578, -0.989], [1.109, -0.015], [0.328, 0.968], [-0.506, -0.76]],
    "P1": [[0.937, 0.349], [0.425, 0.905], [0.91, 0.414], [-0.361, 0.933], [0.83, 0.558], [-0.946, -0.324]],
    "Q1": [[-0.053, -1.174], [-0.958, -0.665], [-0.127, 1.139], [-0.516, 0.982], [-0.429, 0.927], [-0.119, 0.905]],
    "S1": [[-0.707, -0.707], [0.131, 0.991], [0.5, -0.866], [1, 0], [-0.752, 0.659], [-0.966, -0.259]],
    "J1": [[-0.116, -1.153], [0.379, 1.087], [1.128, 0.124], [-0.85, 0.705], [-0.864, -0.557], [0.883, -0.288]],
    "2Q1": [[0.28, 1.141], [-0.413, -1.091], [0.782, -0.838], [-0.616, -0.922], [-0.95, 0.377], [0.686, -0.603]],
    "RHO1": [[1.154, 0.221], [-0.097, -1.162], [-0.498, -1.032], [-0.81, 0.758], [0.251, 0.99], [0.417, 0.812]],
    "MM": [[-0.861, -0.171], [0.73, -0.502], [-0.724, 0.539], [-0.446, -0.82], [0.725, -0.689], [-0.806, 0.705]],
    "MF": [[-1.291, 0.618], [-0.366, 1.358], [-1.294, 0.389], [0.226, 1.233], [1.039, 0.092], [-0.684, 0.447]],
    "SSA": [[-0.654, -0.757], [-0.816, -0.579], [0.981, 0.192], [0.739, -0.673], [0.869, 0.495], [-0.991, 0.136]],
    "SA": [[0.416, -0.909], [-0.304, 0.953], [0.995, 0.096], [0.933, -0.361], [-0.967, -0.256], [0.068, 0.998]],
    "MSF": [[0.139, -0.955], [-0.491, -0.833], [-0.715, 0.659], [-0.203, 0.96], [0.641, -0.768], [0.663, -0.776]],
    "MTM": [[1.387, -0.355], [0.468, 1.326], [0.806, -1.084], [0.976, -0.787], [0.816, -0.649], [0.22, -0.786]],
    "MSQM": [[0.409, 1.372], [1.362, -0.351], [0.717, -1.145], [-1.252, -0.074], [0.763, -0.711], [-0.13, 0.806]],
    "M3": [[0.205, 0.926], [0.352, 0.884], [-0.862, 0.421], [-0.866, -0.443], [-0.663, 0.75], [0.503, -0.9]],
    "MK3": [[-0.473, -0.959], [0.93, 0.523], [0.852, -0.632], [-0.942, 0.46], [-0.776, -0.653], [0.144, -0.956]],
    "2MK3": [[0.024, -1.032], [-0.306, 0.986], [0.994, -0.276], [-0.175, -1.014], [0.743, 0.691], [0.754, -0.637]],
    "M4": [[0.893, -0.266], [-0.802, -0.483], [-0.855, -0.404], [-0.881, 0.39], [0.428, -0.905], [-0.972, 0.375]],
    "MS4": [[-0.139, -0.955], [-0.009, 0.968], [0.928, -0.29], [-0.203, -0.96], [-0.42, -0.908], [-0.34, 0.963]],
    "MN4": [[-0.824, 0.435], [-0.387, -0.852], [0.445, 0.835], [0.078, -0.96], [0.934, -0.361], [0.979, 0.359]],
    "N4": [[0.724, -0.587], [0.164, -0.922], [0.142, -0.935], [0.806, 0.527], [0.926, 0.381], [-0.5, -0.914]],
    "S4": [[-1, 0], [0.866, -0.5], [-0.5, 0.866], [1, 0], [-0.966, -0.259], [0.5, 0.866]],
    "M6": [[-0.816, 0.379], [-0.658, 0.623], [0.566, -0.726], [0.553, 0.766], [-0.123, -0.994], [-0.558, -0.906]],
    "S6": [[0, -1], [-0.707, 0.707], [1, 0], [1, 0], [-0.383, 0.924], [0, 1]],
    "M8": [[0.726, -0.475], [0.41, 0.774], [0.568, 0.691], [0.624, -0.687], [-0.636, -0.775], [0.805, -0.729]],
}


def minutes(*args):
    return datetime(*args, tzinfo=timezone.utc).timestamp() / 60


def test_basis_matches_the_plugin():
    assert sorted(PLUGIN) == sorted(CONSTITUENTS)
    X = design_matrix([minutes(*t) for t in TIMES], list(PLUGIN), {}, {})
    for k, (name, ref) in enumerate(PLUGIN.items()):
        diff = np.abs(X[:, 1 + 2 * k:3 + 2 * k] - np.array(ref))
        assert diff.max() < 0.0006, f"{name}: off by {diff.max():.4f}"


def test_fit_recovers_constants_and_inference():
    """A 46-day series with K2 and P1 at their equilibrium ratios comes back exactly."""
    t = minutes(2026, 11, 6) + 60.0 * np.arange(46 * 24)
    chosen, inferred = choose_constituents(46.0)
    assert inferred == {"K2": "S2", "P1": "K1"}
    ratios = equilibrium_ratios(inferred)
    z = {c: 1.0 / (k + 1) * np.exp(1j * np.radians(37.0 * k)) for k, c in enumerate(chosen)}
    truth = dict(z, **{m: z[ref] * ratios[m][0] for m, ref in inferred.items()})
    full = design_matrix(t, list(truth), {}, {})
    y = 0.1 + full[:, 1:] @ np.ravel([[c.real, c.imag] for c in truth.values()])
    coef, rms, _ = solve_block(design_matrix(t, chosen, inferred, ratios), y[:, None])
    got = coef[1::2, 0] + 1j * coef[2::2, 0]
    assert np.allclose(got, list(z.values()), atol=1e-6)
    assert abs(coef[0, 0] - 0.1) < 1e-6 and rms[0] < 1e-6


def test_norkyst_producer_shares_this_fit():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "NorKyst"))
    import norkyst_to_utcef
    assert norkyst_to_utcef.design_matrix is design_matrix


def test_constituent_choice():
    assert set(CANDIDATES) <= set(CONSTITUENTS)
    short, _ = choose_constituents(46.0)
    assert "MU2" in short and "2N2" not in short and "L2" in short
    year, inferred = choose_constituents(366.0)
    assert sorted(year) == sorted(CANDIDATES) and not inferred


def test_gate_compares_the_constants_with_the_fit():
    k2 = 0.27 * np.exp(-1j * np.radians(53.13))
    fit = {"names": ["S2", "M4"], "inferred": {"K2": "S2"},
           "coef": np.array([[[0.05, 0.6, 0.8, 0.001, 0.0]], [[0.0, 1.0, 0.0, 0.0, 0.001]]]),
           "inferred_z": np.array([[[k2]], [[0.27]]])}

    def err(**changes):
        hc = {"S2": {"u_amplitude": 1.0, "u_phase_g": 53.13, "v_amplitude": 1.0, "v_phase_g": 0.0},
              "K2": {"u_amplitude": 0.27, "u_phase_g": 53.13, "v_amplitude": 0.27, "v_phase_g": 0.0}}
        hc = {n: c for n, c in {**hc, **changes}.items() if c}
        return constants_error({"mean_offset": {"u_residual": 0.05, "v_residual": 0.0},
                                "harmonic_constituents": hc}, fit, 0)
    s2 = {"u_amplitude": 1.0, "u_phase_g": -53.13, "v_amplitude": 1.0, "v_phase_g": 0.0}
    assert err() <= ROUNDING             # M4 below 2 mm/s may be absent
    assert err(S2=s2) > 1.0              # flipped phase sign
    assert err(K2=dict(s2, u_amplitude=3.0)) > 1.0  # wrong inferred constituent
    assert err(K2=None) > ROUNDING       # inferred constituent missing
    assert err(N2=s2) == np.inf          # constituent the fit does not have
    fit["coef"][0, 0, 3] = 0.01
    assert err() > ROUNDING              # M4 missing
    fit["coef"][0, 0, 3] = np.nan
    assert not err() <= ROUNDING
