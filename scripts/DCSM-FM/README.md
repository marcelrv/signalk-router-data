# DCSM-FM tidal streams (Wadden Sea, Ooster- and Westerschelde)

Dense tidal-stream UTCEF for the areas FES2014 cannot resolve (its 1/16° land
mask leaves 2 current points inside the Dutch Wadden). Source: Rijkswaterstaat's
operational DCSM-FM 100 m model via the open NOOS Matroos server, collected
daily by a separate collector (kept outside this repo) into hourly u/v on the
ZUNO v4 grid (~200 m Wadden, ~70–110 m Delta).

Output: `regions/europe/wadden_dcsm_hd.utcef` and `delta_dcsm_hd.utcef`
(catalog ids `utcef_wadden_dcsm_hd`, `utcef_delta_dcsm_hd`; keep the file names
so the ids stay stable). `TEST_RELEASE` in the generator marks a build as a test
("(TEST)" in the title, `test` tag, caveat in the description); it was dropped
at the 28-day rebuild of Dec 2026.

| Script | What it does |
|---|---|
| `dcsm_to_utcef.py` | Harmonic fit of every model cell (one vectorised least-squares; UTide nodal corrections and Greenwich arguments), point placement, UTCEF writer |
| `validate_utcef.py` + `plugin_predict.mjs` | Runs the signalk-tidal-currents plugin's own `utcefSampleAt` on the output and compares with the raw model series |
| `astro_compare.py` | Compares UTCEF (through the plugin) with the tide-only DCSM-FM run (Matroos maps1d `dcsm_fm100m_astro`, no weather) at its ~270 named stations in the Wadden and Delta — the cleanest check of the fit |

```bash
.venv/bin/python scripts/DCSM-FM/dcsm_to_utcef.py --routing nl-routing.sqlite --out dist
.venv/bin/python scripts/DCSM-FM/validate_utcef.py dist/wadden_dcsm_hd.utcef --plot val.png
```

Needs `numpy scipy netCDF4 utide` (and `node` + a built plugin `dist/` for validation;
`matplotlib` for `--plot`).

## Point placement

The plugin answers a position with the **nearest** station, so a point set is
judged by the error every model cell gets from its nearest point. That error
covers every constituent written to the file, inferred ones (K2, P1) included. Seeds go
500 m apart along the routing graph's edges (where people sail); points are then
added greedily where the RMS tidal vector error to the nearest point, or the
distance to it, exceeds the cell's class tolerance:

| class | meaning | tol (m/s RMS, ×`--tol-scale`) | max distance |
|---|---|---|---|
| route | on a route, fast stream (M2 > 0.35 m/s) | 0.05 | 500 m |
| route_slow | on a route, slow water or over flats | 0.07 | 1000 m |
| channel | fast stream off the routes | 0.07 | 1000 m |
| slow | weak flow near the routes | 0.10 | 2000 m |
| flat | dries (u = v = 0 in > 3 % of samples) | 0.15 | 2000 m |
| open | > 2.5 km from any route | 0.08 | 4000 m |

In fast channels neighbouring 200 m cells differ by ~0.065 m/s RMS (median),
so tolerances below that turn every cell into a point. Default scale 2.5.

## Notes and pitfalls

- UTide's Python `FUV` takes proleptic-ordinal days (1970-01-01 = 719163), not
  MATLAB datenum (719529); the 366-day offset shifts M2/O1 phases by ~75°.
  `validate_utcef.py` catches this class of error.
- Dry cells are not masked in the product: velocity reads exactly 0. That is
  kept (a vessel on a dry flat has no current) and used to detect flats.
- Short records: constituents are chosen by the Rayleigh criterion plus
  minimum lengths; constituents the record cannot separate yet are inferred
  from their reference with the equilibrium-tide ratio and the same Greenwich
  phase (`EQ_AMP`): N2 until ~28 days, K2 (from S2) and P1 (from K1) until
  ~6 months. Equilibrium N2 would cost ~0.11 kn median (real N2 lags M2 by
  ~30° here), equilibrium K2 ~0.02 kn.
- The record includes weather, yet the fitted mean flow (`mean_offset`, which
  the plugin adds to every prediction) is mostly tidal residual flow: zeroing
  it raised the RMS against the tide-only run (Delta p50 0.155 → 0.174 m/s,
  Wadden 0.177 → 0.181), so it is exported.
- The open NOOS Matroos keeps only ~14 days for every current source (maps and
  station series alike); longer history is on the login-only Matroos. The
  collector therefore also stores the tide-only station run (`astro1d/`).
- Against the tide-only run (`astro_compare.py`, through the plugin):

  | record | Wadden RMS p50/p90 | Delta RMS p50/p90 | daily speed ratio | set |
  |---|---|---|---|---|
  | 16 days (Nov 2026) | 0.184 / 0.368 m/s | 0.173 / 0.240 m/s | 0.71–1.17 | 2° |
  | 28 days (Dec 2026) | 0.138 / 0.365 m/s | 0.134 / 0.193 m/s | 0.81–1.09 | 1–2° |

  At 15–16 days S2 is poorly separated from M2 and the spring-neap swing is
  exaggerated; inferring S2 from FES then flattened the swing but raised the
  RMS (FES S2 phase is off locally). At 28 days, K2 inferred with FES ratios
  instead of the equilibrium ratio gave the same result to within 0.007 m/s.
  The 28-day numbers are in-sample (the tide-only period equals the fit period).
- Against the BSH North Sea GRIB (surface 1 m, ~5.5 km): raw DCSM vector
  correlation 0.94 (Wadden) / 0.98 (Delta), speeds ~0.8× BSH (surface vs
  depth-averaged), direction within ~10°.
- Licence: Rijkswaterstaat publishes its data as open data under CC0 1.0
  ("open, tenzij"); the derived UTCEF files are CC-BY-4.0 with attribution to
  Rijkswaterstaat / Deltares DCSM-FM and a not-for-navigation disclaimer
  (`metadata.license`, `copyright`, `citation_required`, `data_sources`).
- Rebuild with a longer record when one is available: 6+ months separates
  K2 and P1, 12 months also the long-period terms (MSF, MM, MF). The open
  Matroos keeps only ~14 days, so the collector's archive is the record.
