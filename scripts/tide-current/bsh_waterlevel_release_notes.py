#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
"""
Emit the markdown body of the rolling `bsh-waterlevel-latest` GitHub release
(generate_bsh_waterlevel.py), built from sources/bsh_currents.py so the region
table never drifts from what the generator writes. This release holds water
level only: the BSH surface currents are BSH's own files on the BSH FTP.
Stdlib-only.

Usage:
    python3 bsh_waterlevel_release_notes.py > notes.md
"""

import os
import sys

from currents_release_notes import _COMMON_FOOTER
from datum_vocab import wl_filename

_SOURCES_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sources")
if _SOURCES_DIR not in sys.path:
    sys.path.insert(0, _SOURCES_DIR)
import bsh_currents  # noqa: E402

TITLE = "Water Level Forecasts — North Sea and Baltic Sea (BSH HBM)"
FORECAST_HOURS = 72  # generate_bsh_waterlevel.DEFAULT_FORECAST_HOURS (that module needs numpy)

GRIDS = {"ku": "≈0.5 nmi", "noku": "≈3 nmi"}


def notes() -> str:
    base = bsh_currents.WATERLEVEL_RELEASE_BASE
    lines = [
        f"**Water level forecasts** (+{FORECAST_HOURS} h, hourly) on the grids of the BSH "
        "surface currents for the North Sea and the Baltic Sea, from the BSH HBM model. "
        "Updated twice daily, about 08:30 and 20:30 UTC. No water level for the Elbe.",
        "",
        "| Region | Download | Grid |",
        "|--------|----------|------|",
    ]
    for r in bsh_currents.REGIONS:
        cfg = bsh_currents.WATERLEVEL_REGIONS[r["region_id"]]
        if cfg.get("waterlevel", True) is False:
            continue
        fname = wl_filename(r["region_id"], cfg["vertical_datum"])
        lines.append(f"| {r['name']} | [{fname}]({base}/{fname}) | {GRIDS[cfg['hbm_grid']]} |")
    lines += [
        "",
        "- **Model level, not chart datum:** do not add it to charted depths.",
        *_COMMON_FOOTER,
        "- Data provided by Bundesamt für Seeschifffahrt und Hydrographie (BSH), "
        "[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); cut to the currents grids, "
        "hourly, re-encoded. Not an official BSH product; do not use for primary navigation.",
    ]
    return "\n".join(lines)


def main() -> None:
    print(notes())


if __name__ == "__main__":
    main()
