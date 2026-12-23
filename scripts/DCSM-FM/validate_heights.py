#!/usr/bin/env python3
"""Release gate for a UTCEF file with a height grid (dcsm_heights.py).

- "file": the height grid and its member entry meet the specification, and with
  --currents the dataset of the first member is that of the currents file, so
  readers of UTCEF 1.0/1.1 see the same stations.
- "build": grid, nodes, flags, constituents and the `vertical` metadata are those
  of the *_heights_diag.npz.
- "model" (every node): against the level of the model cell the node lies in,
  every 5th hour of the record, with the weather (the median difference of the
  region at that hour) added to the tide. High water, the level exceeded 2 % of the time, is within
  0.5 m: catches a tide on the wrong side of a dam. The RMS difference over time,
  while the cell is afloat, is at most 0.5 m: catches a tide from the other side of
  an island, which is as high at another time. Where
  the node is not flagged as a flat, low water is within 0.5 m too.
  The mean of that weather and the M2 tide in it are at most 0.15 m: catches an
  error that all nodes share.
- "fit" (every node): the constants in the file against the unrounded ones in
  the *_heights_diag.npz of the build, hourly from the start of the record until
  a year after its end: at most 10 mm.
- "plugin" (sample): the signalk-tidal-currents plugin's harmonic code against
  the constants in the file, over the same period: at most 5 mm. The plugin has
  no height support yet, so the constants are given to it as a current; it needs
  a build that knows every constituent in the file.
- "gauges" (with --rws-cache of rws_gauges.py): against Rijkswaterstaat's hourly
  astronomical tide over its full year. At every gauge of the region that the file
  does not list as "not represented", there is a node within 1 km, the mean level
  is within 0.05 m and the RMS difference at most 0.25 m.

Exits 1 when a check fails.

Usage: validate_heights.py dist-heights/wadden_dcsm_hd.utcef --fit dist-heights/wadden_heights_diag.npz
           --plugin-dist <plugin>/dist [--currents dist/wadden_dcsm_hd.utcef] [--rws-cache DIR]
"""
import argparse
import json
import sys
import tempfile
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "tide-current")]
import height_grid  # noqa: E402
import msl_lat_surface  # noqa: E402
from check_plugin_parity import plugin_predict  # noqa: E402
from dcsm_heights import AFLOAT_MIN, DRY, GAUGE_NODE_M, afloat, at_position, levels  # noqa: E402
from dcsm_to_utcef import LocalXY, design_matrix  # noqa: E402
from rws_gauges import TABLE, series_file  # noqa: E402

MODEL_LIMIT, SHARED_LIMIT = 0.5, 0.15
WET_ENOUGH = 0.9
LEVEL_LIMIT, TIDE_LIMIT = 0.05, 0.25
FIT_LIMIT, PLUGIN_LIMIT = 0.010, 0.005  # m, specs/utcef-specification.md 5.4


def basis(minutes, names):
    """(T, K) complex: the height of constants z is Re(basis @ z)."""
    X = design_matrix(minutes, list(names), {}, {})
    return X[:, 1::2] + 1j * X[:, 2::2]


def matrix(constants, names, n):
    return np.array([constants.get(c, np.zeros(n, complex)) for c in names])


def largest(E, z, h0, chunk=2000):
    """Largest |h0 + Re(E z)| per column of z."""
    return np.concatenate([np.max(np.abs(h0[a:a + chunk] + (E @ z[:, a:a + chunk]).real), axis=0)
                           for a in range(0, z.shape[1], chunk)])


def check_build(doc, diag):
    hg = doc["height_grid"]
    names = set(diag["names"].tolist())
    wrong = [k for k in ("i", "j", "flags") if not np.array_equal(diag[k], hg.get(k))]
    if json.loads(str(diag["grid"])) != hg["grid"]:
        wrong.append("grid")
    if json.loads(str(diag["vertical"])) != doc["metadata"]["vertical"]:
        wrong.append("metadata.vertical")
    if set(hg["constituents"]) - names:  # one of only small terms may be left out of the file
        wrong.append(f"constituents {sorted(set(hg['constituents']) - names)}")
    print(f"{'FAIL' if wrong else 'PASS'} [build]: {', '.join(wrong) or 'nothing'} differs from the diag file")
    return not wrong


def check_model(h0, constants, diag):
    model = np.where(diag["cell_level"] == DRY, np.nan, diag["cell_level"] / np.float32(1000))
    E, z = basis(diag["level_minutes"].astype(float), constants), np.array(list(constants.values()))
    tide = (h0 - diag["sep"] + (E @ z).real).astype(np.float32)
    weather = np.nanmedian(model - tide, axis=1)
    tide += weather[:, None]
    # an error that all nodes share is in there too: a level, or a part of the tide
    level, *m2 = np.linalg.lstsq(design_matrix(diag["level_minutes"].astype(float), ["M2"], {}, {}), weather, rcond=None)[0]
    shared = max(abs(level), np.hypot(*m2))
    flat = (diag["flags"] & height_grid.FLAG_DRIES) != 0
    wet = np.isfinite(model)
    high, m_high = levels(tide, np.ones(len(h0)))[1], levels(model, wet.mean(axis=0))[1]
    # low water over the samples the model has; the build allows a channel a few dry
    # ones, and among every 5th hour that can be a larger part. One that dries is over the limit
    both = np.where(wet, tide, np.nan)[:, ~flat], model[:, ~flat]
    low, m_low = (np.nanpercentile(x, 2, axis=0) for x in both)
    d_low = np.where(wet[:, ~flat].mean(axis=0) >= WET_ENOUGH, np.abs(low - m_low), np.nan)
    far = int(np.sum(~(d_low <= MODEL_LIMIT)))
    seen = np.isfinite(m_high)  # a cell that is hardly ever wet has no high water in these samples
    d_high = np.abs(high - m_high)[seen]
    d = np.where(afloat(model), tide - model, np.nan)
    n = np.sum(np.isfinite(d), axis=0)
    rms = np.sqrt(np.nansum(d ** 2, axis=0) / np.maximum(n, 1))[n >= AFLOAT_MIN]
    ok = bool(np.isfinite(tide).all() and np.all(d_high <= MODEL_LIMIT) and np.all(rms <= MODEL_LIMIT)
              and far == 0 and shared <= SHARED_LIMIT)
    print(f"{'PASS' if ok else 'FAIL'} [model]: high water within {np.max(d_high, initial=0):.2f} m of the model "
          f"({len(h0) - len(d_high)} nodes not seen); RMS over time at most {np.max(rms, initial=0):.2f} m, "
          f"{np.sum(rms > MODEL_LIMIT)} nodes over the limit ({len(h0) - len(rms)} not seen); low water further off "
          f"at {far} of {len(d_low)} nodes that are not flats (limit {MODEL_LIMIT:g} m); weather: mean {level:+.2f} m, M2 {np.hypot(*m2):.2f} m "
          f"(limit {SHARED_LIMIT:g})")
    return ok


def check_fit(h0, constants, diag, minutes):
    names = diag["names"].tolist()
    err = largest(basis(minutes, names), matrix(constants, names, len(h0)) - diag["comp"], h0 - diag["h0"])
    ok = bool(np.all(err <= FIT_LIMIT))
    print(f"{'PASS' if ok else 'FAIL'} [fit]: {len(h0)} nodes, {len(minutes)} hours; largest difference "
          f"{err.max() * 1000:.1f} mm, median node {np.median(err) * 1000:.1f} mm (limit {FIT_LIMIT * 1000:g})")
    return ok


def check_plugin(h0, constants, minutes, dist, n):
    pick = np.sort(np.random.default_rng(1).choice(len(h0), min(n, len(h0)), replace=False))
    feats = []
    for k in pick:
        hc = {c: {"u_amplitude": float(abs(z[k])), "u_phase_g": float(np.degrees(-np.angle(z[k])) % 360),
                  "v_amplitude": 0.0, "v_phase_g": 0.0} for c, z in constants.items()}
        feats.append({"type": "Feature", "id": f"n{k}", "geometry": {"type": "Point", "coordinates": [5.0, 53.0]},
                      "properties": {"station_name": f"n{k}", "prediction_method": "harmonic_constituents_currents",
                                     "data_unit_speed": "meters_per_second", "harmonic_constituents": hc,
                                     "mean_offset": {"u_residual": float(h0[k]), "v_residual": 0.0}}})
    doc = {"metadata": {"schema_version": "1.0.0", "dataset_version": "0", "title": "check",
                        "last_updated": "2026-01-01T00:00:00Z",
                        "region": {"name": "check", "bbox": [4, 52, 6, 54]}},
           "dataset": {"type": "FeatureCollection", "features": feats}}
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / "check.utcef"
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("check.json", json.dumps(doc))
        pred = plugin_predict(path, [f["id"] for f in feats], minutes, dist)
    want = h0[pick] + (basis(minutes, constants) @ np.array(list(constants.values()))[:, pick]).real
    missing = [f["id"] for f in feats if f["id"] not in pred]
    diff = max((float(np.max(np.abs(pred[f"n{k}"][:, 0] - want[:, q]))) for q, k in enumerate(pick)
                if f"n{k}" in pred), default=float("nan"))
    ok = not missing and diff <= PLUGIN_LIMIT  # NaN fails
    print(f"{'PASS' if ok else 'FAIL'} [plugin]: {len(pick)} nodes, {len(minutes)} instants; largest difference "
          f"{diff * 1000:.1f} mm (limit {PLUGIN_LIMIT * 1000:g}); {len(missing)} not loaded")
    return ok


def compare_gauges(doc, h0, constants, cache, xy):
    table, grid = json.loads(TABLE.read_text()), doc["height_grid"]["grid"]
    index = {ij: n for n, ij in enumerate(zip(doc["height_grid"]["i"], doc["height_grid"]["j"]))}
    lon, lat = height_grid.decode(doc)[:2]
    nodes, box = xy(lon, lat), doc["metadata"]["region"]["bbox"]
    surface = msl_lat_surface.read(HERE.parents[1] / "datums" / "msl-lat.gz")[1]
    print("  gauge                                  level error m   tide RMS m   range ratio   p1 / p99 error m")
    rows, bad, checked = [], [], 0
    not_represented = doc["metadata"]["vertical"].get("validation", {}).get("gauges_not_represented", [])
    # by region: a gauge can lie outside the box because the nodes around it are missing
    regions = {g["region"] for g in table["gauges"].values()
               if box[0] <= g["lon"] <= box[2] and box[1] <= g["lat"] <= box[3]}
    for code, g in table["gauges"].items():
        if g["region"] not in regions:
            continue
        k, w = at_position(grid, index, g["lon"], g["lat"])
        if not len(k):
            d = np.hypot(*(nodes - xy([g["lon"]], [g["lat"]])[0]).T)
            if d.min() > GAUGE_NODE_M:
                print(f"  {code:38s} no node within {GAUGE_NODE_M} m")
                if code not in not_represented:
                    checked += 1
                    bad.append(code)
                continue
            k, w = np.array([int(d.argmin())]), np.array([1.0])
        s = np.load(series_file(cache, code, table["year"]))
        z = np.array([c[k] @ w for c in constants.values()])
        # RWS is above NAP; both on LAT through the separation at the gauge's own nodes
        sep = float(msl_lat_surface.separation(surface, lat[k], lon[k]) @ w)
        err = h0[k] @ w + (basis(s["t"], constants) @ z).real - (s["h"] + sep)
        pred = err + s["h"]
        if code not in not_represented:
            checked += 1
            if not (abs(err.mean()) <= LEVEL_LIMIT and err.std() <= TIDE_LIMIT):
                bad.append(code)
        rows.append((err.mean(), err.std(), np.ptp(pred) / np.ptp(s["h"])))
        print(f"  {code:38s} {err.mean():+10.3f} {err.std():13.3f} {rows[-1][2]:12.2f} "
              f"{np.percentile(err, 1):+12.2f} / {np.percentile(err, 99):+.2f}")
    r = np.array(rows).reshape(-1, 3)
    ok = checked > 0 and not bad
    print(f"{'PASS' if ok else 'FAIL'} [gauges]: {', '.join(bad) or 'none'} of {checked} over the limits or without a node; "
          f"not represented: {', '.join(not_represented) or 'none'}")
    if not len(r):
        return False
    print(f"  median of {len(r)}: level {np.median(r[:, 0]):+.3f}, |level| {np.median(np.abs(r[:, 0])):.3f}, "
          f"tide RMS {np.median(r[:, 1]):.3f}, range ratio {np.median(r[:, 2]):.2f}")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("utcef", type=Path)
    ap.add_argument("--fit", type=Path, required=True, help="the *_heights_diag.npz of this build")
    ap.add_argument("--plugin-dist", type=Path, required=True, help="dist/ of a signalk-tidal-currents build")
    ap.add_argument("--currents", type=Path, help="the currents file the heights were added to")
    ap.add_argument("--rws-cache", type=Path, help="hourly series of rws_gauges.py")
    ap.add_argument("-n", type=int, default=200, help="nodes to sample for the plugin check")
    args = ap.parse_args()
    if args.n < 1:
        ap.error("-n must be positive")
    if args.currents and args.currents.resolve() == args.utcef.resolve():
        ap.error("--currents must be the file from before the heights were added")

    try:
        doc = height_grid.read(args.utcef)
    except (height_grid.HeightGridError, zipfile.BadZipFile) as e:
        sys.exit(f"FAIL [file]: {e}")
    if doc is None:
        sys.exit("FAIL [file]: no height grid in the file")
    ok = True
    if args.currents:
        with zipfile.ZipFile(args.utcef) as a, zipfile.ZipFile(args.currents) as b:
            ok = height_grid.read_primary(a)[1]["dataset"] == height_grid.read_primary(b)[1]["dataset"]
    _, _, h0, constants = height_grid.decode(doc)
    print(f"{'PASS' if ok else 'FAIL'} [file]: {len(h0)} nodes, {len(constants)} constituents"
          + (f"; currents dataset {'unchanged' if ok else 'CHANGED'}" if args.currents else ""))

    diag = np.load(args.fit)
    start, end = diag["minutes"].astype(float)
    if not check_build(doc, diag):
        sys.exit(1)
    ok &= check_model(h0, constants, diag)
    ok &= check_fit(h0, constants, diag, np.arange(start, end + 366 * 1440, 60))
    ok &= check_plugin(h0, constants, np.arange(start, end + 366 * 1440, 1471), args.plugin_dist, args.n)
    if args.rws_cache:
        ok &= compare_gauges(doc, h0, constants, args.rws_cache, LocalXY(np.mean(doc["metadata"]["region"]["bbox"][1::2])))
    skipped = [o for o, v in (("--currents", args.currents), ("--rws-cache", args.rws_cache)) if not v]
    if skipped:
        print(f"SKIPPED: the checks of {' and '.join(skipped)}")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
