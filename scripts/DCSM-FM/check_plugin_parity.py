#!/usr/bin/env python3
"""Release gate: the plugin must reproduce the constituents a producer exported.

Three checks on a currents UTCEF from the DCSM-FM or NorKyst producer, using
the *_diag.npz it saves with each build:

- "constants" (all stations): the constants in the file are the fitted
  coefficients in the diag, so the diag belongs to this file and the export is
  right. A fitted constituent may be absent only when it is below 2 mm/s, an
  inferred one only when its reference is absent too.
- "fit" (sample): the signalk-tidal-currents plugin (plugin_predict.mjs) against
  the design matrix the file was fitted with, over the fitted record. Catches a
  file built with another nodal convention.
- "code" (sample): the plugin against dcsm_to_utcef.design_matrix from --start
  over --years years, so nodal terms that move within a year (L2) are covered
  beyond the record.

The left-out constituents are not part of the 5 mm/s limit; what they add up to
is printed for information.

Exits 1 when a check fails, when a station is in no diag, or when the plugin
does not load a sampled station. For the merged NorKyst file pass the diags of all four regions.

Usage: check_plugin_parity.py <utcef> --fit <diag.npz> [...] --plugin-dist <plugin>/dist
"""
import argparse
import datetime as dt
import json
import random
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from dcsm_to_utcef import design_matrix  # noqa: E402

STEP_MIN = 1471  # ~24.5 h: walks through all hours of the day
DROP = 0.002     # m/s: the writers leave out smaller constituents
ROUNDING = 0.0005  # m/s: 4 decimals and 0.01 deg, for amplitudes up to ~5 m/s


def coefficients(props, names):
    """(2, 1 + 2K) from the file's constants: [mean, A cos g, A sin g, ...] for u and v."""
    hc = props["harmonic_constituents"]
    mean = props.get("mean_offset") or {}
    out = []
    for comp in ("u", "v"):
        coef = [mean.get(f"{comp}_residual") or 0.0]
        for n in names:
            c = hc.get(n)
            z = c[f"{comp}_amplitude"] * np.exp(1j * np.radians(c[f"{comp}_phase_g"])) if c else 0j
            coef += [z.real, z.imag]
        out.append(coef)
    return np.array(out)


def producer_predict(props, names, X):
    """(T, 2) u, v in m/s; X has columns [1, cos, sin, ...] for `names`."""
    return X @ coefficients(props, names).T


def constants_error(props, fit, k):
    """Largest difference (m/s) between a station's constants and row k of the
    fit. A fitted constituent may be absent below DROP, an inferred one only
    together with its reference; one the fit does not have gives inf."""
    hc = props["harmonic_constituents"]
    if set(hc) - set(fit["names"]) - set(fit["inferred"]):
        return float("inf")
    names = fit["names"] + list(fit["inferred"])
    z = fit["inferred_z"][:, k]  # A exp(-ig) -> A cos g, A sin g
    fitted = np.hstack([fit["coef"][:, k], np.stack([z.real, -z.imag], axis=2).reshape(2, -1)])
    d = np.abs(coefficients(props, names) - fitted)
    for i, n in enumerate(names):
        if n not in hc:
            amp = np.hypot(fitted[:, 1 + 2 * i], fitted[:, 2 + 2 * i]).max()
            allowed = fit["inferred"][n] not in hc if n in fit["inferred"] else amp < DROP
            d[:, 1 + 2 * i:3 + 2 * i] = 0.0 if allowed else max(amp, 2 * ROUNDING)
    return float(d.max())


def load_fit(path):
    d = np.load(path)
    if "fit_coef" not in d.files:
        sys.exit(f"{path} has no fit_* fields: rebuild with the current producer")
    coef = d["fit_coef"]
    inferred = dict(zip(d["fit_inferred"].tolist(), d["fit_inferred_ref"].tolist())) if "fit_inferred" in d.files else {}
    return {"names": d["fit_names"].tolist(), "X": d["fit_X"], "minutes": d["fit_minutes"].astype(float),
            "row": {i: k for k, i in enumerate(d["fit_ids"].tolist())}, "coef": coef, "inferred": inferred,
            "inferred_z": d["fit_inferred_z"] if inferred else np.empty((2, coef.shape[1], 0), complex)}


def plugin_predict(path, ids, minutes, dist):
    with tempfile.TemporaryDirectory() as td:
        (Path(td) / path.name).write_bytes(path.read_bytes())
        res = subprocess.run(["node", str(HERE / "plugin_predict.mjs"), str(dist.resolve()), td],
                             input=json.dumps({"ids": ids, "times_ms": np.rint(minutes * 60000).astype(np.int64).tolist()}),
                             capture_output=True, text=True)
    if res.returncode:
        sys.exit(f"plugin_predict.mjs failed:\n{res.stderr}")
    return {k: np.array(v) for k, v in json.loads(res.stdout).items()}


def compare(label, path, feats, minutes, names, X, args):
    pred = plugin_predict(path, [f["id"] for f in feats], minutes, args.plugin_dist)
    missing = [f["id"] for f in feats if f["id"] not in pred]
    diff = {f["id"]: float(np.max(np.abs(pred[f["id"]] - producer_predict(f["properties"], names, X))))
            for f in feats if f["id"] in pred}
    worst = max(diff, key=lambda i: np.nan_to_num(diff[i], nan=np.inf), default=None)
    ok = not missing and all(d <= args.tol for d in diff.values())  # NaN fails
    print(f"{'PASS' if ok else 'FAIL'} {path.name} [{label}]: {len(diff)} stations, {len(minutes)} instants, "
          f"{len(names)} constituents; max |difference| {diff.get(worst, float('nan')) * 1000:.3f} mm/s at {worst} "
          f"(limit {args.tol * 1000:g}); {len(missing)} not loaded by the plugin")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("utcef", type=Path)
    ap.add_argument("--fit", nargs="+", type=Path, required=True, help="the producer's *_diag.npz of this build")
    ap.add_argument("--plugin-dist", type=Path, required=True, help="dist/ of a signalk-tidal-currents build (>= 0.7.1)")
    ap.add_argument("-n", type=int, default=200, help="stations to sample for the plugin checks")
    ap.add_argument("--start", default="2026-01-01", help="first instant of the code check (UTC)")
    ap.add_argument("--years", type=float, default=5)
    ap.add_argument("--tol", type=float, default=0.005, help="m/s")
    args = ap.parse_args()
    if args.n < 1 or not args.years > 0:
        ap.error("-n and --years must be positive")

    with zipfile.ZipFile(args.utcef) as z:
        feats = json.loads(z.read(z.namelist()[0]))["dataset"]["features"]
    if not feats:
        sys.exit("no stations in the file")
    if len({f["id"] for f in feats}) != len(feats):
        sys.exit("duplicate station ids in the file")

    # station -> (error, diag); a cell in two NorKyst regions belongs to the diag it matches
    fits, best = [], {}
    for path in args.fit:
        fit = load_fit(path)
        fits.append(fit)
        for f in feats:
            if f["id"] in fit["row"]:
                e = constants_error(f["properties"], fit, fit["row"][f["id"]])
                if f["id"] not in best or not best[f["id"]][0] <= e:
                    best[f["id"]] = (e, fit)
    lost = [f["id"] for f in feats if f["id"] not in best]
    bad = [i for i, (e, _) in best.items() if not e <= ROUNDING]  # NaN is bad
    ok = not lost and not bad
    worst = np.max([e for e, _ in best.values()]) if best else float("nan")
    print(f"{'PASS' if ok else 'FAIL'} {args.utcef.name} [constants]: {len(feats)} stations; max |difference| "
          f"{worst * 1000:.3f} mm/s (limit {ROUNDING * 1000:g}); {len(bad)} over the limit {bad[:3]}; "
          f"{len(lost)} in no --fit file {lost[:3]}")

    constants_ok = ok
    feats = random.Random(1).sample(feats, min(args.n, len(feats)))
    omitted = 0.0
    for fit in fits:
        here = [f for f in feats if f["id"] in best and best[f["id"]][1] is fit]
        if not here:
            continue
        ok &= compare("fit", args.utcef, here, fit["minutes"], fit["names"], fit["X"], args)
        for f in here:
            rest = fit["coef"][:, fit["row"][f["id"]]] - coefficients(f["properties"], fit["names"])
            omitted = max(omitted, float(np.abs(fit["X"] @ rest.T).max()))
    if constants_ok:
        print(f"     {args.utcef.name}: constituents left out (< {DROP * 1000:g} mm/s each) add up to at most "
              f"{omitted * 1000:.1f} mm/s in this sample")
    names = sorted({n for f in feats for n in f["properties"]["harmonic_constituents"]})
    start = dt.datetime.fromisoformat(args.start).replace(tzinfo=dt.timezone.utc).timestamp() / 60
    minutes = start + np.arange(0, args.years * 365.25 * 1440, STEP_MIN)
    ok &= compare("code", args.utcef, feats, minutes, names, design_matrix(minutes, names, {}, {}), args)
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
