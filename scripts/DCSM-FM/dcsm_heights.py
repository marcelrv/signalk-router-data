#!/usr/bin/env python3
"""Tide heights above LAT on a 500 m grid for the Dutch Wadden Sea and the Delta,
as an extra member (UTCEF 1.2.0 height grid) of the DCSM-FM currents files.

Same record, constituent choice and least-squares fit as dcsm_to_utcef.py, on the
water level (`sep`, metres above NAP). Steps:

1. Fit every model cell that is wet for WET_MIN of the time.
2. Sort the cells. Cells that share their high water are the same water: a flat
   has the high water of its channel, a basin behind a dam or a lock has not.
   Where the low water stands above that of the channels around it, it is cut off
   at the ground, which makes the fitted tide too small and its mean too high. Such
   flats, and cells that dry, take the tide of the nearest channel cell with the
   same high water and the same level while the flat is afloat (across an island
   only the time of the tide differs), and are flagged, so that depth = height - drying height comes
   out dry at low water. Everything else (lakes, basins, rain on land) is left out.
3. Resample the complex constants to the grid.
4. Mean level and season. The mean of a record of some weeks holds the weather
   and the season. The mean level is moved to that of Rijkswaterstaat's own
   astronomical tide over a full year (rws_tide.json), by inverse distance from
   the gauges, or by one value per region when leaving out one gauge at a time
   shows that is better. Its yearly term SA is added in the same way.
5. LAT = NLLAT2018, the surface of the Dutch charts, through the `netherlands`
   layer of datums/msl-lat.gz. Nodes outside that layer are not written.

Run it after dcsm_to_utcef.py, which writes a file without heights:
  dcsm_heights.py --file dist/wadden_dcsm_hd.utcef --region wadden --out dist-heights

Prototype: not for navigation.
"""
import argparse
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay, cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / "scripts" / "tide-current")]
import height_grid  # noqa: E402
import msl_lat_surface  # noqa: E402
from dcsm_to_utcef import REGIONS, LocalXY, Record, choose_constituents, design_matrix  # noqa: E402

TITLES = {"wadden": "Dutch Wadden Sea — Tide Heights",
          "delta": "Ooster-/Westerschelde, Voordelta & Maasmond — Tide Heights"}
DLON, DLAT = 0.0075, 0.0045  # 500 m
SPACING_M = 500
# On this day the model got another land mask: some harbours and canals have water
# only since then, others only before.
RECORD_START = "20261126"
WET_MIN = 0.98     # fraction of samples wet for a cell to be fitted
M2_MIN = 0.10      # m: below this a cell is not tidal
Z0_MAX = 1.0       # m above NAP: no tidal water here has a mean level this high
Z0_OFF = 0.25      # m: a mean level this far from the 30 nearest cells of its water is an artefact
NEAR_M = 5000      # how far a flat looks for its channels
STILL_M = 0.1      # m: a level that varies less is no tide
SAME_HIGH = 0.2    # m: high waters (level exceeded 2 % of the time) of one water differ less
AFLOAT = 0.3       # m above its lowest level: there a flat follows its channel
AFLOAT_MIN = 10    # samples needed to compare a flat with a channel
SAME_LEVEL = 0.25  # m RMS: a flat afloat and its channel differ less
CUT_OFF = 0.15     # m: low water this much above that of the channels is cut off by the ground
TRIANGLE = 1.6     # x local cell spacing: do not interpolate across a longer side (a dam or a gap)
GAUGE_MISFIT = 0.30  # RMS misfit / RMS tide: above this the grid does not represent the gauge
GAUGE_NODE_M = 1000
LEVEL_STEP = 5     # every 5th hour of the model level goes to the diag file: all phases of the tide
DRY = -32768       # in that level
# Taken from their reference while the record cannot separate them, with the
# region's median ratio in rws_tide.json. Without NU2 and 2N2 a record of some
# weeks puts their part in N2 and MU2, which is wrong in other months.
INFER = {"N2": "M2", "K2": "S2", "P1": "K1", "Q1": "O1", "NU2": "N2", "2N2": "N2"}


# ── fit ─────────────────────────────────────────────────────────────────────

def fit_series(X, S, wet):
    """Least squares per column of S (T, N), on its finite samples.
    Returns (coef (P, N), RMS of the residual)."""
    coef = np.full((X.shape[1], S.shape[1]), np.nan)
    rms = np.full(S.shape[1], np.nan)
    full = wet == 1
    if full.any():
        coef[:, full] = np.linalg.lstsq(X, S[:, full], rcond=None)[0]
        rms[full] = np.sqrt(np.mean((S[:, full] - X @ coef[:, full]) ** 2, axis=0))
    for i in np.where((wet >= WET_MIN) & ~full)[0]:
        ok = np.isfinite(S[:, i])
        coef[:, i] = np.linalg.lstsq(X[ok], S[ok, i], rcond=None)[0]
        rms[i] = np.sqrt(np.mean((S[ok, i] - X[ok] @ coef[:, i]) ** 2))
    return coef, rms


def gauge_ratios(region, table, pairs):
    """{minor: (amplitude ratio, phase lag difference)}, median of the region's gauges."""
    out = {}
    gauges = [g["constituents"] for g in table["gauges"].values() if g["region"] == region]
    for minor, ref in pairs.items():
        z = np.array([g[minor][0] / g[ref][0] * np.exp(-1j * np.radians(g[minor][1] - g[ref][1])) for g in gauges])
        mid = np.median(z.real) + 1j * np.median(z.imag)
        out[minor] = (float(abs(mid)), float(np.degrees(-np.angle(mid))))
    return out


def levels(S, wet):
    """Low and high water of the cells: the level exceeded 98 % and 2 % of the time.
    A dry sample counts as low, so a cell that dries has no low water (NaN), and
    one that is wet for less than 2 % of the time no high water. A constant level
    is rain or a lake: no high water either."""
    x = np.sort(np.where(np.isfinite(S), S, -np.inf), axis=0)
    low, high = x[int(0.02 * len(x))], x[int(0.98 * (len(x) - 1))]
    first = x[np.minimum(np.sum(~np.isfinite(x), axis=0), len(x) - 1), np.arange(x.shape[1])]
    with np.errstate(invalid="ignore"):  # never wet: -inf - -inf
        high = np.where(x[-1] - first >= STILL_M, high, -np.inf)
    return np.where((wet >= WET_MIN) & np.isfinite(low), low, np.nan), np.where(np.isfinite(high), high, np.nan)


def channel_cells(P, m2, z0, low, high):
    """Mask of the cells whose own fit is a real tide. NaN in m2 = not fitted."""
    idx = np.where((m2 >= M2_MIN) & (z0 <= Z0_MAX) & np.isfinite(low) & np.isfinite(high))[0]  # NaN is False

    def same_water(idx):
        """Per cell the others (positions in idx) within NEAR_M with the same high water."""
        for n, near in enumerate(cKDTree(P[idx]).query_ball_point(P[idx], NEAR_M)):
            near = np.array(near)
            yield n, near[np.abs(high[idx[near]] - high[idx[n]]) <= SAME_HIGH]

    floor = np.array([np.percentile(low[idx[near]], 10) for _, near in same_water(idx)])
    idx = idx[low[idx] <= floor + CUT_OFF]
    # what is left are channels; an odd one, or one with few cells of
    # its own water around it, is a harbour basin or an artefact
    out = np.zeros(len(P), bool)
    for n, near in same_water(idx):
        near = near[near != n]
        near = idx[near[np.argsort(np.sum((P[idx[near]] - P[idx[n]]) ** 2, axis=1))[:30]]]
        out[idx[n]] = len(near) == 30 and abs(z0[idx[n]] - np.median(z0[near])) <= Z0_OFF \
            and m2[idx[n]] >= 0.5 * np.median(m2[near])
    return out


def afloat(level):
    """Mask of the samples (first axis) in which a cell floats freely. NaN = dry."""
    return level > np.fmin.reduce(level) + AFLOAT  # NaN is False


def own_channel(P, S, high, channel):
    """Per cell the channel cell it takes its tide from: itself, or the nearest
    within NEAR_M with the same high water and, while the cell is afloat, the
    same level; -1 when there is none. S is the level (T, N)."""
    src = np.where(channel, np.arange(len(P)), -1)
    ch, todo = np.where(channel)[0], np.where(~channel & np.isfinite(high))[0]
    for n, near in zip(todo, cKDTree(P[ch]).query_ball_point(P[todo], NEAR_M)):
        near = ch[near]
        near = near[np.abs(high[near] - high[n]) <= SAME_HIGH]
        up = afloat(S[:, n])
        if up.sum() < AFLOAT_MIN:
            continue
        near = near[np.argsort(np.sum((P[near] - P[n]) ** 2, axis=1))]
        for a in range(0, len(near), 50):  # the nearest are nearly always good
            some = near[a:a + 50]
            d = S[np.ix_(up, some)] - S[up, n][:, None]
            pairs = np.sum(np.isfinite(d), axis=0)
            same = (pairs >= AFLOAT_MIN) & (np.nansum(d ** 2, axis=0) <= SAME_LEVEL ** 2 * pairs)
            if same.any():
                src[n] = some[np.argmax(same)]
                break
    return src


def cell_spacing(xy2):
    """Largest distance of each cell of the (rows, columns, 2) model grid to its
    neighbours in the grid: 80 m to over 1 km here. 0 for a cell without any."""
    out = np.zeros(xy2.shape[:2])
    for d, a, b in ((np.hypot(*np.moveaxis(np.diff(xy2, axis=0), 2, 0)), np.s_[:-1], np.s_[1:]),
                    (np.hypot(*np.moveaxis(np.diff(xy2, axis=1), 2, 0)), np.s_[:, :-1], np.s_[:, 1:])):
        d = np.nan_to_num(d)
        out[a] = np.maximum(out[a], d)
        out[b] = np.maximum(out[b], d)
    return out


def fit_cells(rec, bbox, xy, region, table):
    lat, lon = rec.lat, rec.lon
    inreg = np.isfinite(lat) & (lon >= bbox[0]) & (lon <= bbox[2]) & (lat >= bbox[1]) & (lat <= bbox[3])
    r, c = np.where(inreg.any(axis=1))[0], np.where(inreg.any(axis=0))[0]
    rows, cols = slice(r.min(), r.max() + 1), slice(c.min(), c.max() + 1)
    chosen = choose_constituents(rec.days)[0]
    inferred = {m: ref for m, ref in INFER.items() if m not in chosen and ref in chosen}
    ratios = gauge_ratios(region, table, inferred)
    X = design_matrix(rec.minutes, chosen, inferred, ratios)
    s = rec.read("sep", rows, cols)
    wet = np.mean(np.isfinite(s), axis=0)
    cell = inreg[rows, cols] & (wet > 0)
    S, wet = s.reshape(len(s), -1)[:, cell.ravel()], wet[cell]
    del s
    coef, rms = fit_series(X, S, wet)
    low, high = levels(S, wet)
    comp = coef[1::2] - 1j * coef[2::2]  # A exp(-ig)
    comp = np.vstack([comp] + [comp[chosen.index(ref)] * ratios[m][0] * np.exp(-1j * np.radians(ratios[m][1]))
                               for m, ref in inferred.items()])
    P = xy(lon[rows, cols][cell], lat[rows, cols][cell])
    # the model grid with its land cells
    on = np.isfinite(lat[rows, cols])
    G = xy(lon[rows, cols][on], lat[rows, cols][on])
    spacing = cell_spacing(xy(lon[rows, cols].ravel(), lat[rows, cols].ravel()).reshape(*on.shape, 2))[on]
    number = np.full(on.shape, -1)
    number[cell] = np.arange(len(P))
    channel = channel_cells(P, np.abs(comp[chosen.index("M2")]), coef[0], low, high)
    src = own_channel(P, S, high, channel)
    flat = (src >= 0) & ~channel
    d = np.hypot(*(P[flat] - P[src[flat]]).T) if flat.any() else np.zeros(1)
    print(f"  record {rec.days:.1f} days; fitted {chosen}; inferred "
          f"{ {m: (r, round(ratios[m][0], 3), round(ratios[m][1], 1)) for m, r in inferred.items()} }\n"
          f"  {len(wet)} cells: {channel.sum()} channel; {flat.sum()} flat, tide from {np.median(d):.0f} m away "
          f"(p95 {np.percentile(d, 95):.0f} m); {np.sum(src < 0)} left out\n"
          f"  residual (weather included) p50 {np.nanmedian(rms):.3f} m")
    return {"P": P, "G": G, "G_cell": number[on], "spacing": spacing,
            "src": src, "channel": channel,
            "comp": comp, "z0": coef[0], "high": high, "S": S, "chosen": chosen, "inferred": inferred}


# ── grid ────────────────────────────────────────────────────────────────────

def lattice(bbox):
    """Grid object covering bbox, on multiples of the spacing."""
    i0, j0 = int(np.floor(bbox[0] / DLON + 1e-6)), int(np.floor(bbox[1] / DLAT + 1e-6))
    return {"lon0": round(i0 * DLON, 6), "lat0": round(j0 * DLAT, 6), "dlon": DLON, "dlat": DLAT,
            "nx": int(np.ceil(bbox[2] / DLON - 1e-6)) - i0 + 1, "ny": int(np.ceil(bbox[3] / DLAT - 1e-6)) - j0 + 1}


def resample(P, values, Q, high, spacing):
    """Constants (K, N) at P, linearly interpolated at Q within triangles of one water
    that do not cross a gap, else those of the nearest point. In one water the high
    waters are the same, and so are the tides over time (the last row is the level)."""
    out = values[:, cKDTree(P).query(Q)[1]].copy()
    tri = Delaunay(P)
    s = tri.find_simplex(Q)
    v = tri.simplices[np.maximum(s, 0)]
    side = np.max([np.hypot(*(P[v[:, a]] - P[v[:, (a + 1) % 3]]).T) for a in range(3)], axis=0)
    lin = (s >= 0) & (side <= TRIANGLE * spacing[v].max(axis=1)) & (np.ptp(high[v], axis=1) <= SAME_HIGH)
    for a in range(3):
        d2 = np.abs(values[:, v[:, a]] - values[:, v[:, (a + 1) % 3]]) ** 2
        lin &= d2[:-1].sum(axis=0) / 2 + d2[-1] <= SAME_LEVEL ** 2
    T = tri.transform[np.maximum(s, 0)]
    b = np.einsum("nij,nj->ni", T[:, :2], Q - T[:, 2])
    b = np.column_stack([b, 1 - b.sum(axis=1)])
    out[:, lin] = np.einsum("knj,nj->kn", values[:, v[lin]], b[lin])
    return out


def at_position(grid, ij_index, lon, lat):
    """(node indices, weights) of the cell corners around a position, bilinear."""
    x, y = (lon - grid["lon0"]) / grid["dlon"], (lat - grid["lat0"]) / grid["dlat"]
    i0, j0 = int(np.floor(x)), int(np.floor(y))
    wx, wy = x - i0, y - j0
    k, w = [], []
    for di, dj, ww in ((0, 0, (1 - wx) * (1 - wy)), (1, 0, wx * (1 - wy)), (0, 1, (1 - wx) * wy), (1, 1, wx * wy)):
        n = ij_index.get((i0 + di, j0 + dj))
        if n is not None and ww > 0:
            k.append(n)
            w.append(ww)
    return np.array(k, dtype=int), np.array(w) / np.sum(w) if w else np.array([])


# ── mean level and season from the gauges ───────────────────────────────────

def idw(P, v, Q, k=4):
    d, i = cKDTree(P).query(Q, k=min(k, len(P)))
    d, i = d.reshape(len(Q), -1), i.reshape(len(Q), -1)
    w = 1 / np.maximum(d, 1000.0) ** 2
    return (w * v[i]).sum(axis=1) / w.sum(axis=1)


def spread(P, v, Q):
    """Values v of the gauges at P carried to Q: inverse distance, or the median
    when that predicts a left-out gauge better. Returns (values, method, RMS
    error at a left-out gauge for both)."""
    keep = [np.arange(len(v)) != n for n in range(len(v))]
    e_idw = np.array([idw(P[k], v[k], P[[n]])[0] - v[n] for n, k in enumerate(keep)])
    e_med = np.array([np.median(v[k].real) + 1j * np.median(v[k].imag) - v[n] for n, k in enumerate(keep)])
    r_idw, r_med = (float(np.sqrt(np.mean(np.abs(e) ** 2))) for e in (e_idw, e_med))
    if r_idw < r_med:
        return idw(P, v, Q), "inverse distance", r_idw, r_med
    med = np.median(v.real) + 1j * np.median(v.imag)
    return np.full(len(Q), med if np.iscomplexobj(v) else med.real), "one value", r_idw, r_med


def gauge_rows(region, table, grid, i, j, xy, names, comp, z0):
    """What the grid gives at each gauge of the region, beside RWS's own tide."""
    index = {ij: n for n, ij in enumerate(zip(i.tolist(), j.tolist()))}
    nodes = xy(grid["lon0"] + i * grid["dlon"], grid["lat0"] + j * grid["dlat"])
    t = np.arange(dt.datetime(table["year"], 1, 1, tzinfo=dt.timezone.utc).timestamp() / 60,
                  dt.datetime(table["year"] + 1, 1, 1, tzinfo=dt.timezone.utc).timestamp() / 60, 60)
    common = [n for n in names if n != "SA"]
    rows = []
    for code, g in table["gauges"].items():
        if g["region"] != region:
            continue
        k, w = at_position(grid, index, g["lon"], g["lat"])
        if not len(k):
            d, n = cKDTree(nodes).query(xy([g["lon"]], [g["lat"]])[0])
            if d > GAUGE_NODE_M:
                print(f"  {code}: no node within {GAUGE_NODE_M} m")
                continue
            k, w = np.array([n]), np.array([1.0])
        rws = {n: a * np.exp(-1j * np.radians(p)) for n, (a, p) in g["constituents"].items()}
        z = np.array([x for n in common for d in [comp[names.index(n), k] @ w - rws[n]] for x in (d.real, -d.imag)])
        rest = [n for n in rws if n not in names and n != "SA"]
        z = np.concatenate([z, [x for n in rest for x in (-rws[n].real, rws[n].imag)]])
        X = design_matrix(t, common + rest, {}, {})[:, 1:]
        tide = np.array([x for n in rws for x in (rws[n].real, -rws[n].imag)])
        tide = np.hypot(np.std(design_matrix(t, list(rws), {}, {})[:, 1:] @ tide), g["rest_rms"])
        rows.append({"code": code, "lon": g["lon"], "lat": g["lat"], "z0": float(z0[k] @ w),
                     "mean": g["mean_above_nap"], "sa": rws["SA"],
                     "misfit": float(np.hypot(np.std(X @ z), g["rest_rms"])), "tide": float(tide)})
    return rows


# ── build ───────────────────────────────────────────────────────────────────

def build(region, rec, table, surface):
    cfg = REGIONS[region]
    xy = LocalXY(np.mean(cfg["bbox"][1::2]))
    fit = fit_cells(rec, cfg["bbox"], xy, region, table)

    grid = lattice(cfg["bbox"])
    jj, ii = np.mgrid[0:grid["ny"], 0:grid["nx"]]
    i, j = ii.ravel(), jj.ravel()
    lon, lat = grid["lon0"] + i * DLON, grid["lat0"] + j * DLAT
    # a node is water when the model cell it lies in is
    d, near = cKDTree(fit["G"]).query(xy(lon, lat))
    inside_grid = d <= fit["spacing"][near]
    near = fit["G_cell"][near]
    water = inside_grid & (near >= 0) & (fit["src"][near] >= 0)
    inside = np.zeros(len(i), bool)
    inside[water] = msl_lat_surface.source_names(surface, lat[water], lon[water]) == "netherlands"
    print(f"  {water.sum()} water nodes, {water.sum() - inside.sum()} of them outside NLLAT2018 and left out")
    i, j, lon, lat = i[inside], j[inside], lon[inside], lat[inside]
    Q = xy(lon, lat)
    use = fit["src"] >= 0
    src = fit["src"][use]
    v = resample(fit["P"][use], np.vstack([fit["comp"][:, src], fit["z0"][src]]), Q, fit["high"][use],
                 fit["spacing"][fit["G_cell"] >= 0][use])
    comp, z0, flat = v[:-1], v[-1].real, ~fit["channel"][near[inside]]
    names = fit["chosen"] + list(fit["inferred"])

    rows = gauge_rows(region, table, grid, i, j, xy, names, comp, z0)
    good = [r for r in rows if r["misfit"] <= GAUGE_MISFIT * r["tide"]]
    for r in rows:
        print(f"    {r['code']:38s} misfit {r['misfit']:.3f} m of {r['tide']:.2f} m RMS tide, record mean - yearly mean "
              f"{r['z0'] - r['mean']:+.3f} m{'' if r in good else '  (not used)'}")
    if len(good) < 2:
        sys.exit(f"{region}: {len(good)} usable gauges; the mean level needs at least 2")
    G = xy(np.array([r["lon"] for r in good]), np.array([r["lat"] for r in good]))
    shift, how, e_idw, e_med = spread(G, np.array([r["mean"] - r["z0"] for r in good]), Q)
    print(f"  mean level: {how}; error at a left-out gauge {e_idw:.3f} m (inverse distance), {e_med:.3f} m (one value)")
    sa, how_sa, s_idw, s_med = spread(G, np.array([r["sa"] for r in good]), Q)
    print(f"  SA: {how_sa}; error at a left-out gauge {s_idw:.3f} / {s_med:.3f} m")
    sep = msl_lat_surface.separation(surface, lat, lon)
    h0 = z0 + shift + sep
    print(f"  {flat.sum()} of {len(i)} nodes are flats")
    print(f"  mean level above NAP p5/p50/p95 {np.percentile(z0 + shift, [5, 50, 95]).round(3)}, "
          f"above LAT {np.percentile(h0, [5, 50, 95]).round(3)}")
    return {"grid": grid, "i": i, "j": j, "h0": h0, "sep": sep, "names": names + ["SA"], "comp": np.vstack([comp, sa]),
            "flags": np.where(flat, height_grid.FLAG_DRIES, 0), "chosen": fit["chosen"],
            "cell_level": fit["S"][::LEVEL_STEP, near[inside]],
            "inferred": fit["inferred"], "good": good,
            "not_represented": sorted({c for c, g in table["gauges"].items() if g["region"] == region}
                                      - {r["code"] for r in good}), "loo": min(e_idw, e_med)}


def millimetres(level):
    """int16, for the diag file; DRY where NaN."""
    return np.where(np.isfinite(level), np.round(np.nan_to_num(level) * 1000), DRY).astype(np.int16)


def document(region, b, rec, year):
    day = [f"{dt.datetime(1970, 1, 1) + dt.timedelta(minutes=int(m)):%Y-%m-%d}" for m in rec.minutes[[0, -1]]]
    now = dt.datetime.now(dt.timezone.utc)
    misfit = [r["misfit"] for r in b["good"]]
    lon = b["grid"]["lon0"] + b["i"] * DLON
    lat = b["grid"]["lat0"] + b["j"] * DLAT
    bbox = [round(float(x), 4) for x in (lon.min(), lat.min(), lon.max(), lat.max())]
    return {
        "metadata": {
            "schema_version": height_grid.SCHEMA_VERSION,
            "content": height_grid.CONTENT,
            "dataset_version": now.strftime("%Y.%m.%d"),
            "last_updated": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
            "title": TITLES[region],
            "description": (
                "Astronomical tide above LAT from harmonic analysis of the water level of Rijkswaterstaat's DCSM-FM "
                f"100 m model over {day[0]} – {day[1]} ({rec.days:.0f} days). Mean level and the yearly term SA are "
                f"adjusted to Rijkswaterstaat's astronomical tide of {year} at {len(b['good'])} gauges. Without wind "
                "and other weather effects, which can change the level by more than a metre. Not for official "
                "navigation: derived from numerical model output, not an official Rijkswaterstaat or Hydrographic "
                "Office product and not endorsed by them; no liability is accepted for errors or for incidents "
                "resulting from its use."),
            "region": {"name": TITLES[region], "bbox": bbox},
            "copyright": ("Derived from DCSM-FM model output (NOOS Matroos) and gauge predictions (WaterWebservices) of "
                          "Rijkswaterstaat (CC0 1.0), and from NSGI NLLAT2018 and NLGEO2018 (CC BY 4.0). Harmonic "
                          "analysis and gridding: signalk-router-data."),
            "license": "CC-BY-4.0",
            "license_url": "https://creativecommons.org/licenses/by/4.0/",
            "data_sources": [
                {"name": "Rijkswaterstaat / Deltares DCSM-FM, via NOOS Matroos", "url": "https://noos.matroos.rws.nl/",
                 "role": "Water level model", "license": "CC0-1.0"},
                {"name": "Rijkswaterstaat WaterWebservices", "url": "https://rijkswaterstaatdata.nl/waterdata/",
                 "role": "Mean level and SA at the gauges", "license": "CC0-1.0"},
                {"name": "NSGI NLLAT2018 and NLGEO2018", "role": "Chart datum", "license": "CC-BY-4.0"},
            ],
            "vertical": {
                "chart_datum": "LAT", "chart_datum_note": "NLLAT2018 (NSGI)", "datum_method": "official_grid",
                "validation": {
                    "reference": f"Rijkswaterstaat astronomical tide, {year}, hourly", "gauges": len(b["good"]),
                    "gauges_not_represented": b["not_represented"],
                    "tide_rms_median_m": round(float(np.median(misfit)), 3),
                    "tide_rms_max_m": round(float(max(misfit)), 3),
                    "mean_level_rms_left_out_gauge_m": round(b["loo"], 3)}},
            "fit": {"record": "/".join(day), "fitted": b["chosen"], "inferred": b["inferred"]},
        },
        "height_grid": {
            "grid": b["grid"], "i": b["i"].tolist(), "j": b["j"].tolist(),
            **height_grid.encode(b["h0"], dict(zip(b["names"], b["comp"]))), "flags": b["flags"].tolist()},
    }


def day(text):
    """YYYYMMDD, as in the names of the daily files."""
    return dt.datetime.strptime(text, "%Y%m%d").strftime("%Y%m%d")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=Path("/home/node/signalkdev/matroos-collector/data"))
    ap.add_argument("--file", type=Path, required=True, help="currents file of the region (not changed)")
    ap.add_argument("--from", dest="start", default=RECORD_START, type=day,
                    help="first day of the record, YYYYMMDD (%(default)s)")
    ap.add_argument("--region", choices=list(REGIONS), required=True)
    ap.add_argument("--out", type=Path, default=Path("dist-heights"),
                    help="directory for the combined file and the *_heights_diag.npz (%(default)s)")
    args = ap.parse_args()
    out = args.out / args.file.name
    if out.resolve() == args.file.resolve():
        ap.error("--out would overwrite --file; give another directory")
    table = json.loads((HERE / "rws_tide.json").read_text())
    surface = msl_lat_surface.read(ROOT / "datums" / "msl-lat.gz")[1]
    rec = Record(args.data, args.start)
    print(f"[{args.region}]")
    b = build(args.region, rec, table, surface)
    doc = document(args.region, b, rec, table["year"])
    args.out.mkdir(parents=True, exist_ok=True)
    height_grid.add_to_file(args.file, doc, out)
    np.savez_compressed(args.out / f"{args.region}_heights_diag.npz", i=b["i"], j=b["j"], h0=b["h0"],
                        names=b["names"], comp=b["comp"], minutes=rec.minutes[[0, -1]],
                        flags=b["flags"], grid=json.dumps(b["grid"]), sep=b["sep"], vertical=json.dumps(doc["metadata"]["vertical"]),
                        level_minutes=rec.minutes[::LEVEL_STEP], cell_level=millimetres(b["cell_level"]))
    print(f"  wrote {out}: {len(b['i'])} nodes, {args.file.stat().st_size / 1e6:.2f} -> {out.stat().st_size / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
