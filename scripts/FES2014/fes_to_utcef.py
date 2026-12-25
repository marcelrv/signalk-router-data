#!/usr/bin/env python3
# Copyright (C) 2026 Marcel Verpaalen
# SPDX-License-Identifier: GPL-3.0-or-later
# Licensed under the GNU General Public License v3.0 or later.
# See the LICENSE file in the repository root, or <https://www.gnu.org/licenses/>.
"""
FES2014 to UTCEF (Unified Tidal and Current Exchange Format) Converter
Generates regional oceanographic databases as `.utcef` files — each a standard
ZIP archive (like .apk/.docx) holding a single `<region>.json` payload member.

FES gives each constituent as an amplitude and a Greenwich phase lag. Between
grid nodes they are interpolated together, as the complex number
amplitude * exp(-i * phase): averaging phases as plain numbers turns 359° and 1°
into 180°. Next to land the usual bilinear weights of the water corners are
used, scaled up to add to 1.

`--refresh` recomputes the constants of existing files and keeps their features,
ids and other metadata, so points removed by cull_near_stations.py stay removed.
"""

import os
import json
import math
import zipfile
import argparse
from datetime import datetime, timezone
import numpy as np
from netCDF4 import Dataset

# UTCEF 1.1.0 §5.3 normative chart_datum vocabulary (1-to-1 with IHO S-100 vertical datums).
VALID_CHART_DATUMS = ("LAT", "MLLW", "MLW", "MLWS", "MLLWS", "MSL", "LOCAL_CD")


def resolve_chart_datum(station):
    """Return validated UTCEF 1.1.0 chart_datum for a height station config."""
    datum = station.get("chart_datum")
    if datum not in VALID_CHART_DATUMS:
        raise ValueError(
            f"station {station.get('id', '?')}: missing or unknown chart_datum {datum!r} "
            f"(expected one of {', '.join(VALID_CHART_DATUMS)})"
        )
    return datum


def build_grid_descriptor(stations, current_grids):
    """Return optional UTCEF 1.1.0 metadata.grid when all current stations lie on a single
    regular geographic lattice (no named current stations and exactly one current_grids entry).
    """
    if len(current_grids) != 1:
        return None
    if any(s.get("prediction_method") == "harmonic_constituents_currents" for s in stations):
        return None
    grid = current_grids[0]
    step = float(grid["step"])
    lat0, lat1 = float(grid["lat_min"]), float(grid["lat_max"])
    lon0, lon1 = float(grid["lon_min"]), float(grid["lon_max"])
    if (
        not all(math.isfinite(v) for v in (step, lat0, lat1, lon0, lon1))
        or step <= 0
        or lat1 < lat0
    ):
        raise ValueError(
            f"invalid current_grid bounds/step: lat=[{lat0}, {lat1}], lon=[{lon0}, {lon1}], step={step}"
        )
    if lon1 < lon0:
        # Crosses 180°: the points are written in -180..180, off a plain lon0 + i * dlon.
        return None
    # build_region rounds emitted coordinates to 4 decimal places; omit metadata.grid
    # if origin or step cannot be represented exactly at that precision.
    if any(abs(v - round(v, 4)) > 1e-9 for v in (lon0, lat0, step)):
        return None
    nrows = int(round((lat1 - lat0) / step))
    ncols = int(round((lon1 - lon0) / step))
    return {
        "lon0": lon0,
        "lat0": lat0,
        "dlon": step,
        "dlat": step,
        "nx": ncols + 1,
        "ny": nrows + 1,
    }


def to_complex(amp, phase_deg):
    """amplitude * exp(-i * phase) as a complex array, NaN where either is masked."""
    a = np.ma.filled(np.ma.asarray(amp).astype(np.float64), np.nan)
    g = np.ma.filled(np.ma.asarray(phase_deg).astype(np.float64), np.nan)
    return a * np.exp(-1j * np.radians(g))


def to_amp_phase(z):
    """(amplitude, Greenwich phase lag in 0..360°) of complex constants."""
    return np.abs(z), np.degrees(-np.angle(z)) % 360.0


def bilinear_interpolate(lon, lat, grid_lon, grid_lat, z):
    """Bilinear interpolation of complex constants `z` (lat, lon; NaN on land).

    `grid_lon` and `grid_lat` ascend; `lon` may be in any 360° range. Corners
    without data are left out and the weights of the others scaled to add to 1,
    so a position on a water node gets exactly that node's value. Returns NaN
    where no corner with a weight has data. Raises ValueError outside the grid.
    """
    lon = np.atleast_1d(np.asarray(lon, dtype=np.float64))
    lat = np.atleast_1d(np.asarray(lat, dtype=np.float64))
    grid_lon = np.asarray(grid_lon, dtype=np.float64)
    grid_lat = np.asarray(grid_lat, dtype=np.float64)
    eps = 1e-9  # float noise only, far below the grid step
    lon = grid_lon[0] + np.mod(lon - grid_lon[0] + eps, 360.0) - eps
    if (lon.max() > grid_lon[-1] + eps or lat.min() < grid_lat[0] - eps
            or lat.max() > grid_lat[-1] + eps):
        raise ValueError("position outside the FES grid window")

    i = np.clip(np.searchsorted(grid_lon, lon, side="right") - 1, 0, len(grid_lon) - 2)
    j = np.clip(np.searchsorted(grid_lat, lat, side="right") - 1, 0, len(grid_lat) - 2)
    wx = np.clip((lon - grid_lon[i]) / (grid_lon[i + 1] - grid_lon[i]), 0.0, 1.0)
    wy = np.clip((lat - grid_lat[j]) / (grid_lat[j + 1] - grid_lat[j]), 0.0, 1.0)

    total = np.zeros(lon.shape, dtype=np.complex128)
    weight = np.zeros(lon.shape)
    for dj, di, w in ((0, 0, (1 - wx) * (1 - wy)), (0, 1, wx * (1 - wy)),
                      (1, 0, (1 - wx) * wy), (1, 1, wx * wy)):
        corner = z[j + dj, i + di]
        ok = np.isfinite(corner) & (w > 1e-6)
        total[ok] += corner[ok] * w[ok]
        weight[ok] += w[ok]
    out = np.full(lon.shape, np.nan, dtype=np.complex128)
    has = weight > 0
    out[has] = total[has] / weight[has]
    return out


def grid_window(nc, lon_min, lat_min, lon_max, lat_max):
    """(columns, row slice, lon, lat) of the FES nodes around a box.

    Columns wrap around the globe, and the returned longitudes ascend without a
    jump, so a box may touch or cross 0° or 180°.
    """
    glon = np.asarray(nc.variables["lon" if "lon" in nc.variables else "longitude"][:], dtype=np.float64)
    glat = np.asarray(nc.variables["lat" if "lat" in nc.variables else "latitude"][:], dtype=np.float64)
    step = glon[1] - glon[0]
    n = len(glon)
    if step <= 0 or not np.allclose(np.diff(glon), step, atol=1e-6) or abs(n * step - 360.0) > step / 2:
        raise ValueError("FES longitudes are not a regular global grid")
    eps = 5e-10  # float noise only; below the tolerance of bilinear_interpolate
    i0 = math.floor((lon_min + eps - glon[0]) / step)
    i1 = math.ceil((lon_max - eps - glon[0]) / step)
    # At most the whole globe, with the first column repeated to close the circle.
    index = np.arange(i0, max(i1, i0 + 1) + 1)[:n + 1]
    j0 = max(int(np.searchsorted(glat, lat_min + eps, side="right")) - 1, 0)
    j1 = min(int(np.searchsorted(glat, lat_max - eps)), len(glat) - 1)
    if j1 <= j0:
        j0, j1 = (j0, j0 + 1) if j0 + 1 < len(glat) else (j0 - 1, j0)
    return index % n, slice(j0, j1 + 1), glon[0] + index * step, glat[j0:j1 + 1]


def read_window(nc, cols, rows, amp_var, phase_var):
    """Complex constants of a window: read the latitude slab, then pick columns."""
    return to_complex(nc.variables[amp_var][rows, :][:, cols],
                      nc.variables[phase_var][rows, :][:, cols])


def extract_from_netcdf(nc_path, lat, lon, amp_var="amplitude", phase_var="phase"):
    """(amplitude, phase in 0..360°) of one FES file at lat, lon."""
    if not os.path.exists(nc_path):
        raise FileNotFoundError(f"Missing FES2014 file: {nc_path}")

    with Dataset(nc_path, "r") as nc:
        cols, rows, wlon, wlat = grid_window(nc, lon, lat, lon, lat)
        z = bilinear_interpolate(lon, lat, wlon, wlat,
                                 read_window(nc, cols, rows, amp_var, phase_var))[0]
    if not np.isfinite(z):
        raise ValueError(f"no FES2014 data around {lat}, {lon} in {os.path.basename(nc_path)}")
    amp, phase = to_amp_phase(z)
    return float(amp), float(phase)


def rounded_phase(phase):
    """Phase to 0.01°, in 0..360 (never 360)."""
    return round(float(phase), 2) % 360.0


# FES2014 distributions differ in how the sub-datasets are named on disk: the
# AVISO+ download used here ships `ocean_tide_extrapolated`,
# `eastward_velocity` and `northward_velocity`, while older layouts use
# `ocean_tide`, `eastward_current` and `northward_current`. Resolve the actual
# directory among the known aliases instead of hardcoding one spelling.
FES_SUBDIR_ALIASES = {
    "height": ["ocean_tide_extrapolated", "ocean_tide"],
    "eastward": ["eastward_velocity", "eastward_current"],
    "northward": ["northward_velocity", "northward_current"],
}


def fes_subdir(fes_root_dir, kind):
    """Return the existing FES2014 sub-dataset directory for `kind`."""
    for name in FES_SUBDIR_ALIASES[kind]:
        p = os.path.join(fes_root_dir, name)
        if os.path.isdir(p):
            return p
    raise FileNotFoundError(
        f"None of {FES_SUBDIR_ALIASES[kind]} found under {fes_root_dir} for '{kind}' data"
    )


class RegionCurrentSampler:
    """Loads the current constituents for a region ONCE (a small sub-grid per
    file), then interpolates any number of points cheaply — essential for dense
    grids, where re-reading the full global FES grids per point would be
    hopelessly slow.
    """

    def __init__(self, fes_root_dir, bbox, constituents, margin=0.5):
        u_dir = fes_subdir(fes_root_dir, "eastward")
        v_dir = fes_subdir(fes_root_dir, "northward")
        lon_min, lat_min, lon_max, lat_max = bbox
        self.grids = {}
        self.sub_lon = None
        self.sub_lat = None
        self.mask = None  # native land/no-data mask (True = land/masked)
        cols = rows = None

        for con in constituents:
            u_file = os.path.join(u_dir, f"{con}.nc")
            v_file = os.path.join(v_dir, f"{con}.nc")
            for path in (u_file, v_file):
                if not os.path.exists(path):
                    raise FileNotFoundError(f"Missing FES2014 file: {path}")
            with Dataset(u_file) as ncu, Dataset(v_file) as ncv:
                if self.sub_lon is None:
                    cols, rows, self.sub_lon, self.sub_lat = grid_window(
                        ncu, lon_min - margin, lat_min - margin, lon_max + margin, lat_max + margin)
                zu = read_window(ncu, cols, rows, "Ua", "Ug")
                zv = read_window(ncv, cols, rows, "Va", "Vg")
            # All velocity constituents share the model's land mask; capture it
            # once (from the first constituent) to gate station placement.
            if self.mask is None:
                self.mask = ~np.isfinite(zu)
            self.grids[con.upper()] = (zu, zv)

    def sample_many(self, lats, lons):
        """One UTCEF `harmonic_constituents` dict (m/s, Greenwich phase) per position."""
        out = [{} for _ in lats]
        if not out:
            return out
        for con, components in self.grids.items():
            columns = []
            for z in components:
                values = bilinear_interpolate(lons, lats, self.sub_lon, self.sub_lat, z)
                bad = np.flatnonzero(~np.isfinite(values))
                if len(bad):
                    raise ValueError(f"no FES2014 current around {lats[bad[0]]}, {lons[bad[0]]} "
                                     f"({len(bad)} position(s), {con})")
                columns += [c.tolist() for c in to_amp_phase(values)]
            for hc, ua, ug, va, vg in zip(out, *columns):
                hc[con] = {
                    "u_amplitude": round(ua / 100.0, 5),  # cm/s -> m/s
                    "u_phase_g": rounded_phase(ug),
                    "v_amplitude": round(va / 100.0, 5),
                    "v_phase_g": rounded_phase(vg),
                }
        return out

    def sample(self, lat, lon):
        """The `harmonic_constituents` dict at one position."""
        return self.sample_many([lat], [lon])[0]

    def is_water(self, lat, lon):
        """True only where FES2014 actually has a current cell (the nearest
        native cell is unmasked). This is the authoritative land/enclosed-water
        test — it excludes land, the IJsselmeer/Markermeer (masked by FES) and
        the bilinear values that otherwise leak a few km onto the coast."""
        if self.mask is None or self.sub_lon is None:
            return False
        lon = self.sub_lon[0] + (lon - self.sub_lon[0]) % 360.0
        j = int(np.abs(self.sub_lat - lat).argmin())
        i = int(np.abs(self.sub_lon - lon).argmin())
        return not bool(self.mask[j, i])


def simulate_relative_table(station_lat, station_lon, ref_port_lat, ref_port_lon, fes_root_dir):
    """Simulates 13 relative stream points using FES2014 constituents."""
    height_dir = fes_subdir(fes_root_dir, "height")
    ref_m2_file = os.path.join(height_dir, "m2.nc")
    ref_s2_file = os.path.join(height_dir, "s2.nc")

    _, ref_m2_phase = extract_from_netcdf(ref_m2_file, ref_port_lat, ref_port_lon)
    _, ref_s2_phase = extract_from_netcdf(ref_s2_file, ref_port_lat, ref_port_lon)

    east_dir = fes_subdir(fes_root_dir, "eastward")
    north_dir = fes_subdir(fes_root_dir, "northward")
    u_m2_file = os.path.join(east_dir, "m2.nc")
    u_s2_file = os.path.join(east_dir, "s2.nc")
    v_m2_file = os.path.join(north_dir, "m2.nc")
    v_s2_file = os.path.join(north_dir, "s2.nc")

    u_m2_amp, u_m2_phase = extract_from_netcdf(u_m2_file, station_lat, station_lon, amp_var="Ua", phase_var="Ug")
    u_s2_amp, u_s2_phase = extract_from_netcdf(u_s2_file, station_lat, station_lon, amp_var="Ua", phase_var="Ug")
    v_m2_amp, v_m2_phase = extract_from_netcdf(v_m2_file, station_lat, station_lon, amp_var="Va", phase_var="Vg")
    v_s2_amp, v_s2_phase = extract_from_netcdf(v_s2_file, station_lat, station_lon, amp_var="Va", phase_var="Vg")

    # Convert cm/s to knots
    cm_to_knots = 0.0194384
    u_m2_amp *= cm_to_knots
    u_s2_amp *= cm_to_knots
    v_m2_amp *= cm_to_knots
    v_s2_amp *= cm_to_knots

    omega_m2 = 28.984104
    omega_s2 = 30.000000

    stream_table = []

    for hour in range(-6, 7):
        t_m2_spring = (ref_m2_phase / omega_m2) + hour
        t_s2_spring = (ref_s2_phase / omega_s2) + hour

        # Neaps: S2 in opposition to M2 at the port's high water.
        t_m2_neap = t_m2_spring
        t_s2_neap = ((ref_s2_phase + 180.0) / omega_s2) + hour

        u_spring = (u_m2_amp * math.cos(math.radians(omega_m2 * t_m2_spring - u_m2_phase)) +
                    u_s2_amp * math.cos(math.radians(omega_s2 * t_s2_spring - u_s2_phase)))
        v_spring = (v_m2_amp * math.cos(math.radians(omega_m2 * t_m2_spring - v_m2_phase)) +
                    v_s2_amp * math.cos(math.radians(omega_s2 * t_s2_spring - v_s2_phase)))

        u_neap = (u_m2_amp * math.cos(math.radians(omega_m2 * t_m2_neap - u_m2_phase)) +
                  u_s2_amp * math.cos(math.radians(omega_s2 * t_s2_neap - u_s2_phase)))
        v_neap = (v_m2_amp * math.cos(math.radians(omega_m2 * t_m2_neap - v_m2_phase)) +
                  v_s2_amp * math.cos(math.radians(omega_s2 * t_s2_neap - v_s2_phase)))

        spring_speed = math.sqrt(u_spring**2 + v_spring**2)
        neap_speed = math.sqrt(u_neap**2 + v_neap**2)
        spring_dir = (90.0 - math.degrees(math.atan2(v_spring, u_spring))) % 360.0

        stream_table.append({
            "hour": hour,
            "direction": round(spring_dir),
            "spring_rate": round(spring_speed, 1),
            "neap_rate": round(neap_speed, 1)
        })

    return stream_table


# Attribution required by section 3.1 of the AVISO License. It is not CC-BY 4.0.
LICENSE_METADATA = {
    "license": "AVISO License",
    "license_url": "https://www.aviso.altimetry.fr/fileadmin/documents/data/License_Aviso.pdf",
    "citation_required": (
        "FES2014 was produced by Noveltis, Legos and CLS and distributed by Aviso+, with support from "
        "Cnes (https://www.aviso.altimetry.fr/). Licensor: CNES. Modified: FES2014a tide currents and "
        "FES2014b tide elevations, interpolated to the positions in this file and converted to UTCEF. "
        "Lyard et al. (2021), https://doi.org/10.5194/os-17-615-2021"),
}

CONSTITUENTS = ["m2", "s2", "n2", "k2", "k1", "o1", "p1", "q1"]


def height_constituents(fes_root_dir, lat, lon):
    """UTCEF `harmonic_constituents` (m, Greenwich phase) of a height station."""
    elevation_dir = fes_subdir(fes_root_dir, "height")
    out = {}
    for con in CONSTITUENTS:
        # FES2014 ocean_tide amplitude is in cm; UTCEF data_unit_height is
        # meters. Phase is a Greenwich phase lag in degrees (UTCEF spec §5.0).
        amp, phase = extract_from_netcdf(os.path.join(elevation_dir, f"{con}.nc"), lat, lon)
        out[con.upper()] = {"amplitude": round(amp / 100.0, 5), "phase_g": rounded_phase(phase)}
    return out


def refresh_file(path, fes_root_dir, now=None):
    """Recompute every FES2014 constant in an existing `.utcef` file, in place.

    Features, ids, coordinates and all other metadata stay as they are; only
    `dataset_version`, `last_updated` and LICENSE_METADATA change. Returns the number of features
    recomputed (0: the file has none and is left untouched).
    """
    with zipfile.ZipFile(path) as zf:
        members = {n: zf.read(n) for n in zf.namelist()}
    inner = next(n for n in members if n.endswith(".json"))
    text = members[inner].decode("utf-8")
    payload = json.loads(text)
    meta = payload["metadata"]
    if (meta.get("catalog") or {}).get("source", "fes2014") != "fes2014" or "FES2014" not in meta.get("description", ""):
        raise ValueError(f"{path}: not a FES2014 file")
    features = payload["dataset"]["features"]
    position = {f["id"]: f["geometry"]["coordinates"][:2] for f in features}
    if len(position) != len(features):
        raise ValueError(f"{path}: duplicate feature ids")

    currents = []
    count = 0
    for f in features:
        props = f["properties"]
        lon, lat = position[f["id"]]
        method = props["prediction_method"]
        if method == "harmonic_constituents_currents":
            currents.append(f)
        elif method == "harmonic_constituents_heights":
            props["harmonic_constituents"] = height_constituents(fes_root_dir, lat, lon)
        elif method == "relative_time_offset":
            ref_lon, ref_lat = position[props["reference_port"]]
            props["tidal_stream_table"] = simulate_relative_table(lat, lon, ref_lat, ref_lon, fes_root_dir)
        else:
            raise ValueError(f"{path}: {f['id']}: unknown prediction_method {method!r}")
        count += 1
    if currents:
        lons, lats = zip(*(position[f["id"]] for f in currents))
        sampler = RegionCurrentSampler(
            fes_root_dir, [min(lons), min(lats), max(lons), max(lats)], CONSTITUENTS)
        for f, hc in zip(currents, sampler.sample_many(lats, lons)):
            f["properties"]["harmonic_constituents"] = hc
    if not count:
        return 0

    now = now or datetime.now(timezone.utc)
    meta.update(LICENSE_METADATA)
    meta["dataset_version"] = now.strftime("%Y.%m.%d")
    meta["last_updated"] = now.strftime("%Y-%m-%dT%H:%M:%SZ")
    # Same indentation as the file had ('{\n "meta...' or '{\n  "meta...').
    indent = len(text) - len(text[1:].lstrip()) - 2 if text.startswith("{\n") else None
    members[inner] = json.dumps(payload, indent=indent, ensure_ascii=False).encode("utf-8")
    tmp = path + ".tmp"
    try:
        with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
            for name, data in members.items():
                zf.writestr(name, data)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return count


def build_region(region_id, config, fes_root_dir, output_dir):
    """Extracts and builds a single regional dataset and saves it to a .utcef.gz file."""
    features = []

    stations = config.get("stations", [])
    current_grids = config.get("current_grids", [])
    port_coords = {s["id"]: (s["lat"], s["lon"]) for s in stations}

    # The region current sampler loads the FES current grids once for the whole
    # region (shared by both named current stations and the dense grids). Built
    # lazily so a heights-only region does not pay for it.
    current_sampler = None

    def get_sampler():
        nonlocal current_sampler
        if current_sampler is None:
            # The box plus every grid and station, which may reach outside it.
            lon0, lat0, lon1, lat1 = config["bbox"]
            spans = [(lon0, lon1)] + [(s["lon"], s["lon"]) for s in stations]
            lats = [lat0, lat1] + [s["lat"] for s in stations]
            for g in current_grids:
                spans.append((float(g["lon_min"]), float(g["lon_max"])))
                lats += [float(g["lat_min"]), float(g["lat_max"])]
            if any(east < west for west, east in spans):
                # Something crosses 180°: work in 0..360, each span unbroken.
                spans = [(west % 360.0, west % 360.0 + east - west + (360.0 if east < west else 0.0))
                         for west, east in spans]
            lons = [lon for span in spans for lon in span]
            current_sampler = RegionCurrentSampler(
                fes_root_dir, [min(lons), min(lats), max(lons), max(lats)], CONSTITUENTS)
        return current_sampler

    print(f"Processing region '{region_id}' ({len(stations)} named station(s), "
          f"{len(current_grids)} current grid(s))...")

    for station in stations:
        station_id = station["id"]
        name = station["name"]
        lat = station["lat"]
        lon = station["lon"]
        method = station["prediction_method"]

        # Canonical identity is the top-level Feature.id (UTCEF spec §4.2);
        # properties.station_id is only an optional alias, so it is omitted here.
        properties = {
            "station_name": name,
            "prediction_method": method
        }

        if method == "harmonic_constituents_heights":
            properties["data_unit_height"] = "meters"
            properties["chart_datum"] = resolve_chart_datum(station)
            if station.get("chart_datum_note"):
                properties["chart_datum_note"] = station["chart_datum_note"]
            properties["mean_sea_level"] = station.get("mean_sea_level", 0.0)
            properties["harmonic_constituents"] = height_constituents(fes_root_dir, lat, lon)

        elif method == "harmonic_constituents_currents":
            properties["data_unit_speed"] = "meters_per_second"
            properties["mean_offset"] = {"u_residual": 0.0, "v_residual": 0.0}
            properties["harmonic_constituents"] = get_sampler().sample(lat, lon)

        elif method == "relative_time_offset":
            ref_port_id = station["reference_port"]
            properties["reference_port"] = ref_port_id
            properties["hours_relative_to"] = "high_water_at_reference_port"
            properties["data_unit_speed"] = "knots"
            properties["interpolation"] = {"method": "linear_range_ratio"}
            
            if ref_port_id not in port_coords:
                raise ValueError(f"{station_id}: unknown reference_port {ref_port_id!r}")
            ref_lat, ref_lon = port_coords[ref_port_id]
            properties["tidal_stream_table"] = simulate_relative_table(
                lat, lon, ref_lat, ref_lon, fes_root_dir
            )

        feature = {
            "type": "Feature",
            "id": station_id,
            "geometry": {
                "type": "Point",
                "coordinates": [round(lon, 5), round(lat, 5)]
            },
            "properties": properties
        }
        features.append(feature)

    # Dense current grids: expand each into harmonic_constituents_currents
    # stations, but ONLY where FES2014 actually has a current cell (strict land
    # mask — no arrows on land, the IJsselmeer, or leaked onto the coast).
    # Multiple grids of different steps may overlap (coarse offshore + fine in
    # the estuaries/Wadden); a shared dedup grid keeps them from stacking.
    grid_seen = set()
    DEDUP_DEG = 0.02  # two nodes closer than this are treated as one
    for grid in current_grids:
        prefix = grid.get("id_prefix", "GRID")
        step = float(grid["step"])
        lat0, lat1 = float(grid["lat_min"]), float(grid["lat_max"])
        lon0, lon1 = float(grid["lon_min"]), float(grid["lon_max"])
        if lon1 < lon0:  # the grid crosses 180°
            lon1 += 360.0
        sampler = get_sampler()
        made = 0
        skipped_land = 0
        skipped_dup = 0
        # Iterate on an integer lattice to avoid floating-point drift.
        nrows = int(round((lat1 - lat0) / step))
        ncols = int(round((lon1 - lon0) / step))
        nodes = []
        for r in range(nrows + 1):
            glat = round(lat0 + r * step, 4)
            for c in range(ncols + 1):
                glon = round(lon0 + c * step, 4)
                if glon > 180.0:
                    glon = round(glon - 360.0, 4)
                if not sampler.is_water(glat, glon):
                    skipped_land += 1
                    continue
                key = (round(glat / DEDUP_DEG), round(glon / DEDUP_DEG))
                if key in grid_seen:
                    skipped_dup += 1
                    continue
                grid_seen.add(key)
                nodes.append((glat, glon))
                made += 1
        constants = sampler.sample_many(*zip(*nodes)) if nodes else []
        for (glat, glon), hc in zip(nodes, constants):
            node_id = f"{prefix}_{glat:.3f}_{glon:.3f}".replace("-", "m").replace(".", "p")
            features.append({
                "type": "Feature",
                "id": node_id,
                "geometry": {"type": "Point", "coordinates": [glon, glat]},
                "properties": {
                    "station_name": f"{prefix} grid {glat:.3f},{glon:.3f}",
                    "prediction_method": "harmonic_constituents_currents",
                    "data_unit_speed": "meters_per_second",
                    "mean_offset": {"u_residual": 0.0, "v_residual": 0.0},
                    "harmonic_constituents": hc,
                },
            })
        print(f"  [Grid '{prefix}' step {step}°] {made} water node(s) added, "
              f"{skipped_land} land skipped, {skipped_dup} dup skipped.")

    metadata = {
        "schema_version": "1.1.0",
        "dataset_version": datetime.now(timezone.utc).strftime("%Y.%m.%d"),
        "title": config["title"],
        "description": "FES2014-derived tidal current database generated by signalk-router-data scripts (https://github.com/marcelrv/signalk-router-data). The underlying FES2014 model is produced by Noveltis, Legos and CLS and distributed by AVISO+. This derived dataset is NOT endorsed by, affiliated with, or supported by AVISO, CNES, or any FES2014 copyright owner. To download or review the raw global FES2014 dataset, visit AVISO+ at: https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/global-tide-fes.html",
        "last_updated": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "region": {
            "name": config.get("title", region_id),
            "bbox": config["bbox"]
        },
        "copyright": "Underlying FES2014 data: Copyright © 2014-ongoing Legos/Noveltis/Cnes/CLS. Derived database packaging: see repository license.",
        **LICENSE_METADATA,
        "data_sources": [
            {"name": "AVISO+ Altimetry Portal", "url": "https://www.aviso.altimetry.fr/", "role": "Distributor"},
            {"name": "LEGOS / Laboratoire d'Etudes en Géophysique et Océanographie Spatiales", "role": "Model Developer"}
        ]
    }
    grid_desc = build_grid_descriptor(stations, current_grids)
    if grid_desc is not None:
        metadata["grid"] = grid_desc

    utcef_payload = {
        "metadata": metadata,
        "dataset": {
            "type": "FeatureCollection",
            "features": features
        }
    }

    # Ensure output directory exists
    os.makedirs(output_dir, exist_ok=True)
    # A `.utcef` file is itself a standard ZIP archive (UTCEF spec "Container":
    # like .apk/.docx) holding a single `<basename>.json` payload member. It can
    # be opened anywhere by renaming the extension to `.zip`.
    output_path = os.path.join(output_dir, f"{region_id}.utcef")
    json_text = json.dumps(utcef_payload, indent=2, ensure_ascii=False)
    with zipfile.ZipFile(output_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
        zf.writestr(f"{region_id}.json", json_text)
    print(f"  [Success] Saved: {output_path}")


def main():
    parser = argparse.ArgumentParser(description="Build regional .utcef files from FES2014, or refresh the constants of existing ones.")
    parser.add_argument("--fes-dir", default="./tide_models/fes2014", help="Path to raw FES2014 NetCDF folder root.")
    parser.add_argument("--config", default="./regions_config.json", help="Path to regional JSON configuration file.")
    parser.add_argument("--output-dir", default="./dist", help="Directory where processed .utcef.gz files will be saved.")
    parser.add_argument("--region", default="all", help="Region ID to build (e.g. 'north_sea', 'english_channel') or 'all'.")

    parser.add_argument("--refresh", nargs="+", metavar="FILE",
                        help="Recompute the constants of these existing .utcef files in place, then stop.")

    args = parser.parse_args()

    if args.refresh:
        for path in args.refresh:
            print(f"  {path}: {refresh_file(path, args.fes_dir)} feature(s) recomputed", flush=True)
        return

    # Load configuration
    if not os.path.exists(args.config):
        print(f"[Error] Configuration file '{args.config}' not found.")
        return

    with open(args.config, "r", encoding="utf-8") as f:
        config_data = json.load(f)

    regions = config_data.get("regions", {})

    # Check FES2014 raw directory
    if not os.path.exists(args.fes_dir):
        print(f"[Warning] Raw FES2014 folder '{args.fes_dir}' was not found.")
        print("Please ensure the uncompressed model is placed in that directory to process targets.")
        return

    # Filter and run
    if args.region == "all":
        for r_id, r_config in regions.items():
            build_region(r_id, r_config, args.fes_dir, args.output_dir)
    else:
        if args.region in regions:
            build_region(args.region, regions[args.region], args.fes_dir, args.output_dir)
        else:
            print(f"[Error] Region '{args.region}' not defined in '{args.config}'.")


if __name__ == "__main__":
    main()
