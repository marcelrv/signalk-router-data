## Gauge check of the NOAA OFS chart-datum water level (2026-11-23 to 2026-12-23)

Made by `scripts/tide-current/validate_ofs.py --end 2026-12-23 --days 30` on 2026-12-25 (CET), public data only:
NOAA OFS regulargrid files (S3 `noaa-nos-ofs-pds`) and CO-OPS observations (preliminary and verified).
gomofs and ciofs were run again on their own (same window) after the owner's gauge decisions: Chatham (8447435,
an unresolved tidal inlet) excluded; Alitak (9457804) accepted on the safe side with a sourced `accept_low`.

| region | verdict | gauges | binding | model |
|---|---|---|---|---|
| sfbofs | fail | 4/5 pass | ok | FVCOM_4.4.7 |
| cbofs | pass | 5/5 pass | ok | nosofs.v3.6.18 |
| ngofs2 | fail | 0/3 pass | ok | FVCOM_4.4.7 |
| sscofs | fail | 0/5 pass | ok | FVCOM_4.4.7 |
| wcofs | fail | 0/5 pass | ok | nosofs.v3.6.18 |
| gomofs | pass | 4/4 pass | ok | nosofs.v3.6.18 |
| dbofs | pass | 4/4 pass | ok | nosofs.v3.6.18 |
| tbofs | pass | 5/5 pass | ok | nosofs.v3.6.18 |
| ciofs | pass | 4/4 pass | ok | nosofs.v3.6.18 |
| leofs | pass | 5/5 pass | ok | FVCOM_4.4.7 |
| lmhofs | pass | 4/4 pass | ok | FVCOM_4.4.7 |
| loofs | pass | 4/4 pass | ok | FVCOM_4.4.7 |
| lsofs | pass | 5/5 pass | ok | FVCOM_4.4.7 |

### sfbofs: fail

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model FVCOM_4.4.7 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9415102 | Martinez-Amorco Pier | 0.1 | 720 | +0.10 | -0.35 | +0.10 | 0.08 | +0.23 | 0 | 1.05 | -10 | fail: bias +0.10 m > +0.10 (too much water); warning: p95 +0.23 m > +0.15 |
| 9414863 | Richmond | 0.6 | 720 | +0.03 | -0.35 | +0.03 | 0.07 | +0.14 | 0 | 1.04 | +0 | pass |
| 9414523 | Redwood City | 0.5 | 720 | +0.08 | -0.35 | +0.09 | 0.15 | +0.31 | 0 | 0.99 | -20 | pass; warning: p95 +0.31 m > +0.15 |
| 9415020 | Point Reyes | 0.2 | 720 | -0.00 | -0.35 | -0.01 | 0.06 | +0.09 | 0 | 1.02 | +0 | pass |
| 9414290 | San Francisco | 0.3 | 717 | +0.06 | -0.35 | +0.06 | 0.06 | +0.16 | 0 | 1.02 | +0 | pass; warning: p95 +0.16 m > +0.15 |

### cbofs: pass

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model nosofs.v3.6.18 (708 files); files missing 12 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8636580 | Windmill Point | 0.3 | 708 | +0.02 | -0.35 | +0.02 | 0.06 | +0.10 | 0 | 0.91 | +0 | pass |
| 8575512 | Annapolis | 1.0 | 708 | +0.06 | -0.35 | +0.06 | 0.07 | +0.17 | 0 | 0.96 | +20 | pass; warning: p95 +0.17 m > +0.15 |
| 8632200 | Kiptopeke | 0.9 | 708 | +0.06 | -0.35 | +0.06 | 0.09 | +0.19 | 1 | 0.96 | +20 | pass; warning: p95 +0.19 m > +0.15 |
| 8571421 | Bishops Head | 0.6 | 708 | +0.06 | -0.35 | +0.05 | 0.09 | +0.21 | 0 | 1.06 | +30 | pass; warning: p95 +0.21 m > +0.15 |
| 8637689 | Yorktown USCG Training Center | 1.1 | 708 | +0.07 | -0.35 | +0.07 | 0.10 | +0.21 | 0 | 0.98 | +30 | pass; warning: p95 +0.21 m > +0.15 |

### ngofs2: fail

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model FVCOM_4.4.7 (240 files); files missing 0 of 240, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8773259 | Port Lavaca | 0.1 | 240 | +0.13 | -0.35 | +0.13 | 0.06 | +0.22 | 0 | 0.78 | +20 | fail: bias +0.13 m > +0.10 (too much water); warning: p95 +0.22 m > +0.15 |
| 8767961 | Bulk Terminal | 0.9 | 240 | +0.11 | -0.35 | +0.12 | 0.09 | +0.23 | 1 | 0.88 | +20 | fail: bias +0.11 m > +0.10 (too much water); warning: p95 +0.23 m > +0.15 |
| 8771367 | Sabine Offshore Light | 2.5 | 0 | – | – | – | – | – | – | – | – | no data: 0 matched samples |
| 8760721 | Pilottown | 1.2 | 240 | +0.43 | -0.35 | +0.44 | 0.09 | +0.56 | 1 | 0.79 | +10 | fail: bias +0.43 m > +0.10 (too much water); warning: p95 +0.56 m > +0.15 |
| 8777812 | Rincon Del San Jose | – | 0 | – | – | – | – | – | – | – | – | excluded: CO-OPS has no MLLW at this station (non-tidal; it offers MSL and NAVD only), checked 2026-12-24 |

### sscofs: fail

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model FVCOM_4.4.7 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9439099 | Wauna | 0.3 | 720 | +0.91 | -0.35 | +0.92 | 0.14 | +1.09 | 4 | 0.95 | +10 | fail: bias +0.91 m > +0.10 (too much water); warning: p95 +1.09 m > +0.15 |
| 9444090 | Port Angeles | 0.8 | 720 | +0.28 | -0.35 | +0.30 | 0.15 | +0.52 | 6 | 0.91 | -10 | fail: bias +0.28 m > +0.10 (too much water); warning: p95 +0.52 m > +0.15 |
| 9435380 | South Beach | 0.9 | 720 | +0.22 | -0.35 | +0.24 | 0.13 | +0.40 | 4 | 0.96 | +10 | fail: bias +0.22 m > +0.10 (too much water); warning: p95 +0.40 m > +0.15 |
| 9441102 | Westport | 0.8 | 720 | +0.28 | -0.35 | +0.29 | 0.14 | +0.52 | 4 | 0.95 | +0 | fail: bias +0.28 m > +0.10 (too much water); warning: p95 +0.52 m > +0.15 |
| 9437540 | Garibaldi | 0.4 | 720 | +0.24 | -0.35 | +0.24 | 0.20 | +0.64 | 5 | 0.92 | -20 | fail: bias +0.24 m > +0.10 (too much water); warning: p95 +0.64 m > +0.15 |

### wcofs: fail

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model nosofs.v3.6.18 (240 files); files missing 0 of 240, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9431647 | Port Orford | 7.0 | 240 | +0.21 | -0.35 | +0.23 | 0.11 | +0.36 | 3 | 0.97 | +0 | fail: bias +0.21 m > +0.10 (too much water); warning: p95 +0.36 m > +0.15 |
| 9441102 | Westport | 7.9 | 240 | +0.30 | -0.35 | +0.31 | 0.18 | +0.60 | 2 | 1.01 | +20 | fail: bias +0.30 m > +0.10 (too much water); warning: p95 +0.60 m > +0.15 |
| 9419750 | Crescent City | 7.4 | 240 | +0.25 | -0.35 | +0.26 | 0.10 | +0.40 | 1 | 0.98 | +0 | fail: bias +0.25 m > +0.10 (too much water); warning: p95 +0.40 m > +0.15 |
| 9449880 | Friday Harbor | 5.2 | 240 | +0.22 | -0.35 | +0.30 | 0.47 | +0.86 | 3 | 0.92 | -60 | fail: bias +0.22 m > +0.10 (too much water); warning: p95 +0.86 m > +0.15 |
| 9410230 | La Jolla | 6.0 | 240 | +0.24 | -0.35 | +0.25 | 0.11 | +0.41 | 2 | 0.96 | +0 | fail: bias +0.24 m > +0.10 (too much water); warning: p95 +0.41 m > +0.15 |

### gomofs: pass

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model nosofs.v3.6.18 (240 files); files missing 0 of 240, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8447636 | New Bedford Harbor | 2.2 | 240 | -0.12 | -0.35 | -0.15 | 0.23 | +0.26 | 3 | 0.68 | -20 | pass; warning: p95 +0.26 m > +0.15 |
| 8447930 | Woods Hole | 1.8 | 240 | +0.08 | -0.35 | +0.09 | 0.12 | +0.27 | 2 | 1.04 | +0 | pass; warning: p95 +0.27 m > +0.15 |
| 8413320 | Bar Harbor | 1.3 | 240 | +0.03 | -0.35 | +0.02 | 0.16 | +0.32 | 2 | 1.03 | +0 | pass; warning: p95 +0.32 m > +0.15 |
| 8411060 | Cutler Farris Wharf | 2.0 | 240 | -0.10 | -0.35 | -0.10 | 0.17 | +0.18 | 2 | 0.99 | +0 | pass; warning: p95 +0.18 m > +0.15 |
| 8447435 | Chatham | – | 0 | – | – | – | – | – | – | – | – | excluded: tidal inlet the model does not resolve: amplitude ratio 1.43, lag +40 min, bias +0.21 m over 2026-11-23..12-23 (validate_ofs.py); excluded by the owner 2026-12-25, as in #56 |

### dbofs: pass

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model nosofs.v3.6.18 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8546252 | Bridesburg | 0.4 | 720 | -0.02 | -0.35 | -0.00 | 0.19 | +0.25 | 3 | 0.99 | +10 | pass; warning: p95 +0.25 m > +0.15 |
| 8537121 | Ship John Shoal | 1.0 | 89 | -0.07 | -0.35 | -0.06 | 0.12 | +0.11 | 0 | 0.97 | +0 | no data: coverage 12% < 60% |
| 8536110 | Cape May | 1.1 | 720 | -0.12 | -0.35 | -0.12 | 0.14 | +0.12 | 1 | 0.97 | -10 | pass |
| 8539094 | Burlington, Delaware River | 0.8 | 720 | +0.06 | -0.35 | +0.07 | 0.24 | +0.40 | 5 | 1.00 | +20 | pass; warning: p95 +0.40 m > +0.15 |
| 8540433 | Marcus Hook | 0.9 | 720 | -0.02 | -0.35 | -0.02 | 0.16 | +0.21 | 2 | 0.94 | +0 | pass; warning: p95 +0.21 m > +0.15 |

### tbofs: pass

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model nosofs.v3.6.18 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8726607 | Old Port Tampa | 1.3 | 720 | -0.01 | -0.35 | -0.00 | 0.08 | +0.12 | 0 | 0.98 | +0 | pass |
| 8726520 | St. Petersburg | 1.1 | 720 | +0.01 | -0.35 | +0.02 | 0.08 | +0.14 | 0 | 1.00 | -10 | pass |
| 8726674 | East Bay | 0.6 | 675 | -0.01 | -0.35 | -0.01 | 0.09 | +0.12 | 0 | 1.01 | -10 | pass |
| 8726384 | Port Manatee | 1.1 | 527 | -0.01 | -0.35 | -0.01 | 0.08 | +0.13 | 0 | 1.03 | +0 | pass |
| 8726724 | Clearwater Beach | 1.4 | 720 | -0.05 | -0.35 | -0.05 | 0.08 | +0.07 | 0 | 0.98 | +0 | pass |

### ciofs: pass

`zetatomllw` on MLLW, 2026-11-23 to 2026-12-23; model nosofs.v3.6.18 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9455500 | Seldovia | 1.8 | 720 | -0.01 | -0.35 | +0.01 | 0.27 | +0.39 | 1 | 1.04 | +10 | pass; warning: p95 +0.39 m > +0.15 |
| 9455760 | Nikiski | 2.1 | 720 | -0.20 | -0.35 | -0.18 | 0.26 | +0.22 | 1 | 1.07 | +10 | pass; warning: p95 +0.22 m > +0.15 |
| 9455920 | Anchorage | 1.7 | 720 | +0.08 | -0.35 | +0.07 | 0.39 | +0.73 | 2 | 1.01 | +10 | pass; warning: p95 +0.73 m > +0.15 |
| 9457804 | Alitak | 0.6 | 720 | -0.37 | -0.35 | -0.35 | 0.19 | -0.08 | 4 | 1.07 | +10 | pass; warning: safe side, bias -0.37 m < -0.35, accepted: NOAA's MSL-MLLW offset at this cell (1.732 m) is 0.15 m below the CO-OPS datum sheet for Alitak (MSL-MLLW 1.882 m, epoch 2012-2016, accepted 2020-08-31), more than the shortfall past the floor; the water left out is on the safe side |

### leofs: pass

`zeta` on LWD, 2026-11-23 to 2026-12-23; model FVCOM_4.4.7 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9063053 | Fairport | 2.5 | 720 | +0.02 | -0.35 | +0.03 | 0.03 | +0.06 | 0 | 0.71 | -40 | pass |
| 9044020 | Gibraltar | 1.2 | 720 | +0.05 | -0.35 | +0.05 | 0.08 | +0.18 | 0 | 0.89 | -80 | pass; warning: p95 +0.18 m > +0.15 |
| 9063079 | Marblehead | 1.3 | 720 | +0.02 | -0.35 | +0.02 | 0.05 | +0.10 | 0 | 0.72 | +10 | pass |
| 9063028 | Sturgeon Point | 1.9 | 720 | +0.08 | -0.35 | +0.08 | 0.06 | +0.18 | 0 | 0.78 | +0 | pass; warning: p95 +0.18 m > +0.15 |
| 9063020 | Buffalo | 1.2 | 720 | +0.07 | -0.35 | +0.07 | 0.07 | +0.17 | 1 | 0.75 | +0 | pass; warning: p95 +0.17 m > +0.15 |
| 9034052 | St Clair Shores | – | 0 | – | – | – | – | – | – | – | – | excluded: Lake St. Clair: not in the model grid (no wet cell within 40 km, checked 2026-12-24); its LWD (174.4 m IGLD85) is not the lake's of this model |
| 9044036 | Fort Wayne | – | 0 | – | – | – | – | – | – | – | – | excluded: Detroit River: not in the model grid (no wet cell within 20 km, checked 2026-12-24) |

### lmhofs: pass

`zeta` on LWD, 2026-11-23 to 2026-12-23; model FVCOM_4.4.7 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9075035 | Essexville | 2.3 | 720 | -0.03 | -0.35 | -0.03 | 0.06 | +0.05 | 0 | 0.91 | +50 | pass |
| 9075002 | Lakeport | 2.4 | 715 | -0.01 | -0.35 | -0.01 | 0.03 | +0.04 | 0 | 0.86 | +10 | pass |
| 9014098 | Fort Gratiot | 2.0 | 405 | -0.03 | -0.35 | -0.03 | 0.03 | +0.02 | 0 | 0.88 | +30 | no data: coverage 56% < 60% |
| 9087088 | Menominee | 2.7 | 720 | -0.01 | -0.35 | -0.01 | 0.04 | +0.05 | 0 | 0.74 | +10 | pass |
| 9075014 | Harbor Beach | 2.6 | 720 | +0.01 | -0.35 | +0.01 | 0.02 | +0.04 | 0 | 0.87 | +40 | pass |
| 9034052 | St Clair Shores | – | 0 | – | – | – | – | – | – | – | – | excluded: Lake St. Clair: not in the model grid (no wet cell within 40 km, checked 2026-12-24); its LWD (174.4 m IGLD85) is not the lake's of this model |
| 9014070 | Algonac | – | 0 | – | – | – | – | – | – | – | – | excluded: St. Clair River: not in the model grid (no wet cell within 40 km, checked 2026-12-24) |

### loofs: pass

`zeta` on LWD, 2026-11-23 to 2026-12-23; model FVCOM_4.4.7 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9052058 | Rochester | 2.3 | 720 | +0.00 | -0.35 | +0.00 | 0.01 | +0.03 | 0 | 0.91 | +10 | pass |
| 9052076 | Olcott | 1.8 | 720 | -0.02 | -0.35 | -0.02 | 0.02 | +0.01 | 0 | 0.98 | +10 | pass |
| 9052030 | Oswego | 2.3 | 720 | +0.00 | -0.35 | +0.00 | 0.02 | +0.03 | 0 | 0.76 | +10 | pass |
| 9052000 | Cape Vincent | 1.2 | 720 | +0.04 | -0.35 | +0.04 | 0.03 | +0.09 | 0 | 0.72 | +40 | pass |

### lsofs: pass

`zeta` on LWD, 2026-11-23 to 2026-12-23; model FVCOM_4.4.7 (720 files); files missing 0 of 720, unreadable 0. r = model − observed (m), r > 0 is too much water.

| gauge | name | km | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9099004 | Point Iroquois | 2.5 | 720 | +0.06 | -0.35 | +0.06 | 0.05 | +0.13 | 0 | 0.83 | +40 | pass |
| 9099018 | Marquette C.G. | 2.0 | 720 | +0.01 | -0.35 | +0.01 | 0.03 | +0.06 | 0 | 0.99 | +70 | pass |
| 9099090 | Grand Marais, Lake Superior | 1.6 | 720 | +0.01 | -0.35 | +0.01 | 0.03 | +0.05 | 0 | 1.10 | +70 | pass |
| 9099044 | Ontonagon | 1.7 | 720 | -0.00 | -0.35 | -0.00 | 0.02 | +0.04 | 0 | 1.07 | +50 | pass |
| 9076070 | S.W. Pier, St. Marys River | 1.7 | 720 | +0.01 | -0.35 | +0.01 | 0.11 | +0.20 | 0 | 1.08 | +30 | pass; warning: p95 +0.20 m > +0.15 |
