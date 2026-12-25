<!-- The intro and the notes under the regions are written by hand: validate_datum.py does not write them, so keep them when replacing this file after a re-run. -->

## Gauge check of the BSCD2000 separation grids (2026-11-24 to 2026-12-24)

The separation is each gauge's lowest monthly offset of BAL `sla` from BSCD2000 over 2025-11 to 2026-10 (scripts/tide-current/bal_datum_offsets.json), spread by inverse distance. This check uses a later window: one winter month of the analysis series, so it does not cover the other seasons or the forecasts. Most gauges here were in the fit; 22 passing ones were not (12 without December or January in the fit's window, 10 with too few months), so they check the spread. The leave-one-out in that file checks each gauge against the other sites (worst +0.07 m, Kolka). Russian waters, the Lithuanian coast and German waters have no separation (charts not known to be on BSCD2000).

### bal_bothnian_bay: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Raahe | 0.9 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.04 | +0.04 | 0 | 1.08 | -40 | pass |
| Furuogrund | 0.9 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.04 | +0.03 | 0 | 1.06 | -40 | pass |
| Oulu | 0.8 | gauge offsets | 720 | -0.03 | -0.35 | -0.04 | 0.07 | +0.09 | 0 | 1.13 | -80 | pass |
| Stromoren | 1.5 | gauge offsets | 479 | -0.01 | -0.35 | -0.01 | 0.04 | +0.04 | 0 | 0.98 | -30 | pass |
| Kemi | 0.2 | gauge offsets | 720 | -0.03 | -0.35 | -0.02 | 0.06 | +0.06 | 0 | 1.12 | -40 | pass |
| KalixStoron | 0.6 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.05 | +0.04 | 0 | 1.07 | -40 | pass |
| KalixKarlsborg | 1.6 | gauge offsets | 720 | -0.02 | -0.35 | -0.01 | 0.05 | +0.06 | 0 | 1.08 | -40 | pass |

### bal_bothnian_sea: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GavleHamn | 0.6 | gauge offsets | 720 | -0.03 | -0.35 | -0.04 | 0.03 | +0.01 | 0 | 0.98 | -10 | pass |
| Bonan | 0.8 | gauge offsets | 718 | -0.03 | -0.35 | -0.03 | 0.03 | +0.01 | 0 | 0.97 | -20 | pass |
| Rauma | 0.9 | gauge offsets | 715 | -0.02 | -0.35 | -0.02 | 0.04 | +0.04 | 0 | 1.11 | -30 | pass |
| LjusneLotsstation | 0.4 | gauge offsets | 715 | -0.02 | -0.35 | -0.03 | 0.02 | +0.01 | 0 | 1.00 | -30 | pass |
| Pori | 0.4 | gauge offsets | 720 | -0.03 | -0.35 | -0.02 | 0.03 | +0.01 | 0 | 1.03 | -30 | pass |
| Kaskinen | 0.5 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.03 | 0 | 1.05 | -30 | pass |
| Spikarna | 0.8 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.02 | +0.01 | 0 | 1.00 | -30 | pass |

### bal_gulf_of_finland: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Dirhami | 0.9 | gauge offsets | 659 | +0.01 | -0.35 | +0.01 | 0.03 | +0.06 | 0 | 1.00 | -30 | pass |
| Paldiski | 1.3 | gauge offsets | 658 | -0.03 | -0.35 | -0.03 | 0.03 | +0.02 | 0 | 1.02 | -30 | pass |
| Paldiski2 | 1.0 | gauge offsets | 720 | -0.04 | -0.35 | -0.04 | 0.03 | +0.01 | 0 | 1.02 | -30 | pass |
| Tallinn | 1.5 | gauge offsets | 680 | -0.04 | -0.35 | -0.04 | 0.03 | +0.01 | 0 | 1.03 | -30 | pass |
| Muuga | 0.9 | gauge offsets | 668 | -0.04 | -0.35 | -0.05 | 0.04 | +0.01 | 0 | 0.98 | -20 | pass |
| Miinisadam | 0.8 | gauge offsets | 695 | -0.03 | -0.35 | -0.03 | 0.03 | +0.02 | 0 | 1.01 | -30 | pass |
| NarvaJoesuu | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| NarvaJoesuu2 | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| Pirita | 0.7 | gauge offsets | 720 | -0.04 | -0.35 | -0.04 | 0.03 | +0.01 | 0 | 1.03 | -30 | pass |
| Kunda | 0.2 | gauge offsets | 720 | -0.09 | -0.35 | -0.10 | 0.05 | -0.01 | 0 | 1.04 | -40 | pass |
| Leppneeme | 0.7 | gauge offsets | 651 | -0.03 | -0.35 | -0.03 | 0.04 | +0.04 | 0 | 0.99 | -40 | pass |
| Eisma | 1.1 | gauge offsets | 496 | -0.07 | -0.35 | -0.08 | 0.04 | -0.00 | 0 | 1.00 | -30 | pass |
| Loksa | 1.4 | gauge offsets | 720 | -0.05 | -0.35 | -0.05 | 0.04 | +0.01 | 0 | 1.02 | -10 | pass |
| Kelnase | 0.4 | gauge offsets | 667 | -0.03 | -0.35 | -0.03 | 0.04 | +0.03 | 0 | 0.98 | -40 | pass |
| Tallinnamadal | 0.5 | gauge offsets | 667 | -0.03 | -0.35 | -0.03 | 0.06 | +0.08 | 0 | 0.98 | -90 | pass |
| Hanko | 0.6 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.03 | +0.02 | 0 | 0.95 | -30 | pass |
| Kronstadt | – | – | 0 | – | – | – | – | – | – | – | – | excluded: datum 'BHS77' needs an offset to chart datum |
| Helsinki | 1.4 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.04 | +0.03 | 0 | 0.97 | -40 | pass |
| Porvoo | 0.3 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.04 | +0.04 | 0 | 0.99 | -40 | pass |
| Hamina | 0.5 | gauge offsets | 713 | -0.04 | -0.35 | -0.04 | 0.05 | +0.04 | 0 | 1.06 | -30 | pass |

Checked on the Estonian and Finnish coasts. The Russian part (east of the boxes in generate_datum_separation.NO_SEPARATION) has no separation; Kronstadt reports BHS77, and both Narva-Jõesuu gauges stand on the border river, in the cut.

### bal_hano_bornholm: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Ronne | 0.6 | gauge offsets | 246 | -0.02 | -0.35 | -0.02 | 0.03 | +0.03 | 0 | 0.93 | -10 | no data: coverage 34% < 60% |
| Tejn | 1.3 | gauge offsets | 245 | -0.01 | -0.35 | -0.01 | 0.03 | +0.04 | 0 | 0.93 | -30 | no data: coverage 34% < 60% |
| Kungsholmsfort | 1.3 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.03 | 0 | 0.88 | -20 | pass |
| Karlshamn | 1.4 | gauge offsets | 717 | -0.02 | -0.35 | -0.02 | 0.04 | +0.03 | 0 | 0.88 | -20 | pass |
| Verko | 0.9 | gauge offsets | 711 | -0.02 | -0.35 | -0.02 | 0.04 | +0.03 | 0 | 0.86 | -20 | pass |

Checked on the Swedish coast only. The Bornholm gauges (Rønne, Tejn) had a third of the window's hours; they are in the offsets. German waters around Adlergrund (west of 14.6 E) have no separation.

### bal_high_coast_kvarken: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Lunde | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| Vaasa | 0.8 | gauge offsets | 714 | -0.02 | -0.35 | -0.03 | 0.04 | +0.05 | 0 | 1.12 | -30 | pass |
| Skagsudde2 | 1.3 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.02 | 0 | 1.00 | -40 | pass |
| Holmsund | 0.6 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.02 | 0 | 1.03 | -80 | pass |
| Pietarsaari | 0.5 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.04 | +0.04 | 0 | 1.06 | -80 | pass |
| Ratan | 1.3 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.03 | 0 | 1.03 | -50 | pass |

### bal_kalmar_gotland: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Oskarshamn | 0.5 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.03 | 0 | 0.87 | -30 | pass |
| OlandsNorraUdde | 0.9 | gauge offsets | 720 | -0.01 | -0.35 | -0.01 | 0.03 | +0.03 | 0 | 0.82 | +30 | pass |
| Simpevarp | 0.3 | gauge offsets | 720 | +0.01 | -0.35 | +0.01 | 0.03 | +0.05 | 0 | 0.87 | -20 | pass |
| Visby | 1.3 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.02 | +0.01 | 0 | 0.89 | -30 | pass |
| Slite | 0.6 | gauge offsets | 718 | +0.01 | -0.35 | +0.01 | 0.03 | +0.05 | 0 | 0.84 | -30 | pass |
| Vastervik | 0.8 | gauge offsets | 720 | -0.01 | -0.35 | -0.01 | 0.03 | +0.03 | 0 | 0.86 | -30 | pass |
| Arko | 1.1 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.02 | +0.02 | 0 | 0.85 | -30 | pass |
| Juten | 1.1 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.04 | +0.04 | 0 | 0.86 | -80 | pass |
| OxelosundVinterklasen | 1.6 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.02 | 0 | 0.84 | -30 | pass |
| LandsortNorra | 1.0 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.02 | +0.01 | 0 | 0.81 | -30 | pass |

### bal_kattegat: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Grena | 0.3 | gauge offsets | 403 | -0.05 | -0.35 | -0.05 | 0.06 | +0.04 | 0 | 0.93 | +20 | no data: coverage 56% < 60% |
| Udbyhoej | 1.5 | gauge offsets | 523 | -0.02 | -0.35 | -0.03 | 0.11 | +0.17 | 0 | 0.92 | +70 | pass; warning: p95 +0.17 m > +0.15 |
| Halmstad | 0.8 | gauge offsets | 707 | -0.04 | -0.35 | -0.04 | 0.06 | +0.05 | 0 | 0.88 | +30 | pass |
| Falkenberg | 1.9 | gauge offsets | 720 | -0.01 | -0.35 | -0.01 | 0.05 | +0.07 | 0 | 0.87 | +30 | pass |
| Varberg2 | 0.4 | gauge offsets | 703 | -0.01 | -0.35 | -0.01 | 0.05 | +0.07 | 0 | 0.89 | +40 | pass |
| Ringhals | 2.8 | gauge offsets | 720 | -0.01 | -0.35 | -0.01 | 0.05 | +0.07 | 0 | 0.91 | +40 | pass |
| Onsala | 1.0 | gauge offsets | 720 | -0.04 | -0.35 | -0.04 | 0.05 | +0.05 | 0 | 0.91 | +40 | pass |
| Frederikshavn | 0.9 | gauge offsets | 405 | -0.04 | -0.35 | -0.04 | 0.07 | +0.08 | 0 | 1.00 | +50 | no data: coverage 56% < 60% |
| Vinga2 | 1.0 | gauge offsets | 718 | +0.00 | -0.35 | -0.00 | 0.06 | +0.10 | 0 | 0.91 | +40 | pass |
| TanguddenGBGHamn | 1.7 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.06 | +0.07 | 0 | 0.93 | +40 | pass |
| GoteborgKrossholmen | 1.2 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.06 | +0.07 | 0 | 0.94 | +40 | pass |
| GoteborgEriksberg | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| GoteborgHisingsbron | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| GoteborgTingstadstunneln | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| GoteborgLarjeholm | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| GoteborgAgnesberg | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| Marstrand | 0.5 | gauge offsets | 720 | -0.02 | -0.35 | -0.03 | 0.07 | +0.10 | 0 | 0.94 | +40 | pass |
| Stenungsund | 0.8 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.06 | +0.09 | 0 | 0.94 | +10 | pass |
| Kristineberg | – | – | 0 | – | – | – | – | – | – | – | – | excluded: datum 'MSL' needs an offset to chart datum |
| Brofjorden | 0.6 | gauge offsets | 720 | -0.02 | -0.35 | -0.03 | 0.07 | +0.11 | 0 | 0.99 | +40 | pass |
| Uddevalla | 0.8 | gauge offsets | 720 | -0.01 | -0.35 | -0.01 | 0.07 | +0.11 | 0 | 0.93 | +20 | pass |
| Smogen | 0.8 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.07 | +0.09 | 0 | 0.98 | +40 | pass |
| Kungsvik | 0.6 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.08 | +0.12 | 0 | 1.03 | +50 | pass |
| VikerTG | – | – | 0 | – | – | – | – | – | – | – | – | excluded: datum 'MSL' needs an offset to chart datum |

Checked on the Swedish coast and at Udbyhøj; Grenå and Frederikshavn had too few hours in the window. The Göta älv gauges in Göteborg have no model cell within reach. Udbyhøj (mouth of Randers Fjord) has a p95 warning, not a failure.

### bal_poland_lithuania: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Gdansk | 1.1 | gauge offsets | 686 | -0.04 | -0.35 | -0.04 | 0.03 | +0.01 | 0 | 0.88 | -20 | pass |
| Darlowo | 2.1 | gauge offsets | 704 | +0.03 | -0.35 | +0.03 | 0.04 | +0.09 | 0 | 0.91 | -30 | pass |
| Ustka | 0.6 | gauge offsets | 703 | -0.03 | -0.35 | -0.03 | 0.03 | +0.01 | 0 | 0.93 | -30 | pass |
| Wladyslawowo | 1.5 | gauge offsets | 707 | -0.04 | -0.35 | -0.04 | 0.04 | +0.01 | 0 | 0.91 | -30 | pass |
| Ronne | 0.6 | gauge offsets | 246 | -0.02 | -0.35 | -0.02 | 0.03 | +0.03 | 0 | 0.93 | -10 | no data: coverage 34% < 60% |
| Tejn | 1.3 | gauge offsets | 245 | -0.01 | -0.35 | -0.01 | 0.03 | +0.04 | 0 | 0.93 | -30 | no data: coverage 34% < 60% |
| Simrishamn | 1.1 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.03 | 0 | 0.90 | -20 | pass |

Checked on the Polish coast (and Simrishamn). East of 19.6 E (Kaliningrad, Lithuania), in the Russian part of the Gulf of Gdańsk and in German waters (Pomeranian Bay, Adlergrund, off Usedom) there is no separation; the In Situ BAL product has no tide gauge in the eastern part.

### bal_riga_estonia: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Liepaja | 0.9 | gauge offsets | 699 | -0.03 | -0.35 | -0.04 | 0.04 | +0.02 | 0 | 0.87 | +30 | pass |
| Lielupe | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| Daugavgriva | 0.9 | gauge offsets | 678 | -0.02 | -0.35 | -0.02 | 0.04 | +0.03 | 0 | 1.11 | -20 | pass |
| Skulte | 0.9 | gauge offsets | 713 | -0.01 | -0.35 | -0.01 | 0.04 | +0.05 | 0 | 0.95 | -20 | pass |
| Mersrags | 2.3 | gauge offsets | 686 | -0.04 | -0.35 | -0.04 | 0.08 | +0.07 | 0 | 0.80 | +30 | pass |
| Ventspils | 1.1 | gauge offsets | 679 | -0.04 | -0.35 | -0.04 | 0.03 | +0.01 | 0 | 0.93 | +30 | pass |
| Roja | 1.5 | gauge offsets | 682 | -0.04 | -0.35 | -0.03 | 0.03 | +0.01 | 0 | 0.97 | -20 | pass |
| Kolka | 1.2 | gauge offsets | 708 | -0.02 | -0.35 | -0.02 | 0.05 | +0.06 | 0 | 0.89 | -30 | pass |
| Salacgriva | 3.0 | gauge offsets | 690 | -0.03 | -0.35 | -0.03 | 0.03 | +0.02 | 0 | 0.99 | -30 | pass |
| Ruhnu | 0.8 | gauge offsets | 720 | -0.04 | -0.35 | -0.04 | 0.04 | +0.02 | 0 | 0.93 | -30 | pass |
| Montu | 0.9 | gauge offsets | 720 | -0.05 | -0.35 | -0.05 | 0.03 | +0.00 | 0 | 0.93 | -20 | pass |
| Haademeeste | 0.5 | gauge offsets | 720 | -0.06 | -0.35 | -0.07 | 0.04 | -0.01 | 0 | 1.01 | -30 | pass |
| Kihnu | 1.2 | gauge offsets | 676 | -0.04 | -0.35 | -0.04 | 0.04 | +0.02 | 0 | 1.03 | -30 | pass |
| Roomassaare | 1.0 | gauge offsets | 720 | -0.07 | -0.35 | -0.07 | 0.04 | -0.01 | 0 | 0.99 | -20 | pass |
| Munalaiu | 0.5 | gauge offsets | 700 | -0.04 | -0.35 | -0.04 | 0.04 | +0.02 | 0 | 1.01 | -30 | pass |
| Papissaare | 1.6 | gauge offsets | 706 | -0.04 | -0.35 | -0.04 | 0.04 | +0.02 | 0 | 0.88 | -30 | pass |
| Parnu | 1.4 | gauge offsets | 720 | -0.03 | -0.35 | -0.02 | 0.06 | +0.07 | 0 | 1.04 | -20 | pass |
| Kuivastu | 0.5 | gauge offsets | 698 | -0.06 | -0.35 | -0.06 | 0.03 | -0.00 | 0 | 1.02 | -20 | pass |
| Virtsu2 | 1.4 | gauge offsets | 713 | -0.08 | -0.35 | -0.08 | 0.03 | -0.02 | 0 | 1.03 | -20 | pass |
| Virtsu | 1.3 | gauge offsets | 700 | -0.05 | -0.35 | -0.06 | 0.04 | +0.01 | 0 | 1.03 | -20 | pass |
| Triigi | 1.1 | gauge offsets | 639 | -0.03 | -0.35 | -0.03 | 0.03 | +0.02 | 0 | 0.97 | +30 | pass |
| Soru | 0.6 | gauge offsets | 698 | -0.03 | -0.35 | -0.03 | 0.03 | +0.02 | 0 | 0.96 | +30 | pass |
| Heltermaa2 | 1.0 | gauge offsets | 713 | -0.02 | -0.35 | -0.02 | 0.03 | +0.03 | 0 | 1.04 | -30 | pass |
| Heltermaa | 1.0 | gauge offsets | 590 | -0.03 | -0.35 | -0.03 | 0.03 | +0.01 | 0 | 0.97 | +30 | pass |
| Rohukula | 1.3 | gauge offsets | 654 | -0.01 | -0.35 | -0.01 | 0.04 | +0.05 | 0 | 1.11 | -20 | pass |
| Ristna | 1.0 | gauge offsets | 698 | -0.07 | -0.35 | -0.06 | 0.04 | -0.01 | 0 | 0.79 | -30 | pass |
| Haapsalu | 0.8 | gauge offsets | 720 | -0.06 | -0.35 | -0.06 | 0.03 | +0.00 | 0 | 0.99 | -20 | pass |
| Dirhami | 0.9 | gauge offsets | 659 | +0.01 | -0.35 | +0.01 | 0.03 | +0.06 | 0 | 1.00 | -30 | pass |

### bal_stockholm_aland: pass

2026-11-24 to 2026-12-24; r = model + separation − observed (m), r > 0 is too much water.

| gauge | km | surface | n | bias | min bias | median | dRMSE | p95 calm | storm d | amp | lag min | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Soru | 0.6 | gauge offsets | 698 | -0.03 | -0.35 | -0.03 | 0.03 | +0.02 | 0 | 0.96 | +30 | pass |
| LandsortNorra | 1.0 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.02 | +0.01 | 0 | 0.81 | -30 | pass |
| NynasFiskehamn | 0.9 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.03 | +0.02 | 0 | 0.81 | -30 | pass |
| Ristna | 1.0 | gauge offsets | 698 | -0.07 | -0.35 | -0.06 | 0.04 | -0.01 | 0 | 0.79 | -30 | pass |
| Norvik | 0.5 | gauge offsets | 699 | +0.02 | -0.35 | +0.01 | 0.11 | +0.04 | 1 | 0.49 | -80 | pass |
| E4BronSodertalje | – | – | 0 | – | – | – | – | – | – | – | – | no cell: no model cell with a separation nearby |
| Stockholm | 0.7 | gauge offsets | 720 | -0.03 | -0.35 | -0.02 | 0.03 | +0.01 | 0 | 0.93 | -40 | pass |
| StockholmFrihamnen | 0.6 | gauge offsets | 720 | -0.01 | -0.35 | -0.01 | 0.03 | +0.03 | 0 | 0.93 | -40 | pass |
| Degerby | 2.4 | gauge offsets | 718 | -0.03 | -0.35 | -0.03 | 0.02 | +0.00 | 0 | 0.93 | -30 | pass |
| Forsmark | 1.4 | gauge offsets | 720 | -0.03 | -0.35 | -0.03 | 0.02 | +0.01 | 0 | 0.98 | -30 | pass |
| Turku | 0.4 | gauge offsets | 720 | -0.02 | -0.35 | -0.02 | 0.04 | +0.04 | 0 | 1.12 | -30 | pass |
| Bonan | 0.8 | gauge offsets | 718 | -0.03 | -0.35 | -0.03 | 0.03 | +0.01 | 0 | 0.97 | -20 | pass |
