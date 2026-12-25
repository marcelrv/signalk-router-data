# Tide/Current Data Source Catalog Specification

This document defines the schema of `tide-current-index.json` — the machine-readable catalog of tidal current data sources for the [SignalK Tidal Currents](https://github.com/marcelrv/signalk-tidal-currents) plugin.

> **Status: `1.2.0` is a draft.** The released version is `1.1.0`, and the published index
> declares `1.1.0`. Everything marked 1.2.0 may still change until UTCEF 1.2.0 is final.

## Changelog

- **1.2.0** (draft, not released; additive):
  - `utcef` files: optional `contents`, `vertical_datum` and `datum_method`, mirrored from the
    height grid inside the file (section 3.4).
  - The tag `water-level` also marks a `utcef` source that holds a height grid next to its
    currents.
  - *Proposal:* section 3.5, reference time: section 1 of a template-based GRIB2 file, currents and
    water level alike, holds the model run, or says that the run is unknown.

- **1.1.0** (additive; a 1.0.0 consumer that ignores unknown types keeps working):
  - New source type `grib2-waterlevel`: forecast water level (sea surface height) on the grid of a
    `grib2` currents source (section 9).
  - New source type `grib2-datum-separation`: static GRIB2 grids that convert between vertical
    datums (section 10).
  - New fields on `grib2-waterlevel` sources: `quantity`, `units`, `currents_source_id`,
    `vertical_datum`, `datum_method`; on its files: `currents_region_id`, `vertical_datum`,
    `datum_method`, `datum_conversions`.
  - Vertical datum vocabulary and `datum_method` vocabulary (section 9.2).
  - Tags `water-level` and `model-datum`.
  - Section 10 clarifications, no field changes: the separation file name rule (R2), and what a
    `model_native` separation includes.
  - Optional `datum_validated` boolean on `grib2-datum-separation` files (section 10).
  - Optional `datum_validated` boolean on `grib2-waterlevel` files (section 9.1), and
    `provider_field` allowed with `lwd` (section 9.2).
  - Vertical datum `bscd2000` (Baltic Sea Chart Datum 2000) and `datum_method`
    `gauge_offsets` (section 9.2); a second separation source, `bscd2000_separation`
    (section 10).
- **1.0.0**: first published version.

## 1. Format Overview

```json
{
  "catalog_schema_version": "1.1.0",
  "version": 1,
  "generated": "2026-07-03T10:30:00Z",
  "source_count": 2,
  "sources": [ ... ]
}
```

## 2. Top-Level Fields

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `catalog_schema_version` | String | Yes | SemVer of this catalog specification (e.g. `"1.1.0"`) |
| `version` | Integer | Yes | Backward-compatible numeric version (same major as `catalog_schema_version`) |
| `generated` | String | Yes | ISO 8601 UTC timestamp when the catalog was generated |
| `source_count` | Integer | Yes | Number of entries in the `sources` array |
| `sources` | Array | Yes | List of tidal current data source entries |

## 3. Source Entry Schema

Each entry in the `sources` array describes one upstream data provider and its downloadable files.

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `id` | String | Yes | Unique stable identifier for this source |
| `source` | String | Yes | Machine-readable provider code for grouping/filtering (e.g. `"noaa"`, `"opencpn"`) |
| `type` | String | Yes | Data format: `"harmonic"` for XTide/OpenCPN harmonic files, `"grib2"` for GRIB2 gridded forecasts, `"grib2-waterlevel"` for GRIB2 water-level forecasts (section 9), `"grib2-datum-separation"` for datum separation grids (section 10), `"utcef"` for UTCEF datasets (see `specs/utcef-specification.md`). A consumer ignores a source whose `type` it does not know. |
| `name` | String | Yes | Human-readable source name |
| `description` | String | Yes | Longer description of the data and its coverage |
| `contributor` | String | Yes | Organization that provides the data |
| `url` | String | Yes | URL to the provider's homepage or data documentation |
| `tags` | Array | Yes | Array of tag strings for filtering and categorization |
| `region` | Object | Yes | Geographic scope of the source |
| `update_check` | Object | Yes | Mechanism for detecting new versions |
| `files` | Array | Yes | List of downloadable file entries |

### 3.1 `region` Object

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `name` | String | Yes | Human-readable region name |
| `bounding_box` | Object | Yes | Geographic bounding box (`min_lat`, `min_lon`, `max_lat`, `max_lon`) |
| `boundary_geometry` | Object | Yes | GeoJSON Polygon or MultiPolygon for map rendering |

### 3.2 `update_check` Object

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `method` | String | Yes | Update detection method: `"sha256"` for static files, `"expiry"` for time-based |
| `last_checked` | String | Yes | ISO 8601 UTC timestamp of last verification |
| `max_age_hours` | Integer | No | Required for `"expiry"`: max age before re-download (e.g. `24`) |
| `latest_cycle` | String | No | For `"expiry"`: ISO 8601 UTC timestamp of the latest known forecast cycle |

### 3.3 File Entry Schema

Files can be either **static** (direct URL with integrity hash) or **template-based** (parameterized URL for time-series data).

#### Static File

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `filename` | String | Yes | Name of the file |
| `url` | String | Yes | Direct download URL |
| `sha256` | String | Yes | Hex SHA-256 hash for integrity |
| `size_bytes` | Integer | Yes | File size in bytes |

#### Template-Based File

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `region_id` | String | Yes | Identifier for the geographic sub-region |
| `name` | String | Yes | Human-readable region name |
| `description` | String | Yes | Description of the sub-region |
| `boundary_geometry` | Object | Yes | GeoJSON polygon of the sub-region for map rendering |
| `type` | String | Yes | `"forecast"` or `"nowcast"` |
| `variant` | String | No | Disambiguates multiple files that would otherwise share `region_id` + `type` (see below) |
| `url_template` | String | Yes | URL template with `{YYYYMMDD}`, `{HH}`, `{hour:03d}` variables |
| `forecast_hours` | Array | Yes | Array of forecast hour offsets (e.g. `[24, 48, 72]`) |
| `cycle_hours` | Array | Yes | Array of cycle hours (e.g. `["00"]`) |

**`region_id` + `type` + `variant` together must be unique within a source.** A source normally
bundles every forecast horizon it publishes into ONE template file (`forecast_hours: [24, 48,
72]` with one `url_template` parameterized by `{hour:03d}`) — that's the preferred shape, and
`variant` should be omitted (defaults to absent). Only use `variant` when a source genuinely
cannot bundle its horizons into one file/cycle — e.g. BSH publishes each forecast day as a
separate physical file with its own cycle-availability (day+1 at both the 00Z and 12Z cycles,
day+2/day+3 only at 12Z), which a single shared `cycle_hours` can't express. In that case, emit
one template file entry per horizon with the SAME `region_id`/`type` and a distinct `variant`
(e.g. `"+24h"`, `"+48h"`, `"+72h"`) so consumers can tell them apart and download/track each one
independently. A consumer that predates `variant` will still see these as ambiguous — this is an
additive, backward-compatible field, not a `catalog_schema_version` major bump, but producers
should prefer bundling over `variant` whenever the upstream data allows it.

### 3.4 Contents of `utcef` files (1.2.0)

A UTCEF file can hold currents, tide heights, or both (`specs/utcef-specification.md`). The heights
of a region travel inside its existing currents file, so the source keeps its `id`, `filename` and
`type`. A static file entry of a `utcef` source may have:

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `contents` | Array | With a height grid | What the file holds: `"currents"`, `"water_level"` or both. Absent means not stated |
| `vertical_datum` | String | With a height grid | Datum of the height grid, from section 9.2 |
| `datum_method` | String | With a height grid that has one method | Datum method of the height grid, from section 9.2 |

- `"water_level"` in `contents` means a height grid (UTCEF section 5.4). Single height stations do
  not count, and the datum fields never describe them.
- `vertical_datum` is the grid's `chart_datum`: `LAT` → `lat`, `MLLW` → `mllw`, `MSL` → `msl`.
- `datum_method` is the grid's `vertical.datum_method`, and is left out when the grid has none (a grid
  on several datum surfaces with different methods, such as the English Channel).
- These fields are for display and filtering. The values inside the file are authoritative: a
  consumer never takes a datum for the heights from the catalog, and the file name rule R1
  (section 9.1) does not apply.
- `update_check.method` stays `"sha256"`. The heights are astronomical predictions: they have no
  model run, and no `latest_cycle`.
- A consumer that does not know a value of these fields ignores the field, not the
  file. The refusal rules of sections 9.2 and 9.3 are for `grib2-waterlevel` files.
- A source whose file holds a height grid has the tag `water-level`.
- The UTCEF collector (`sources/utcef_regions.py`) fills the fields and the tag from the file and checks the
  member summary against the height grid. On a mismatch `generate_index.py` reports the
  file, keeps the source without these fields, and exits 1, so no index is committed.

### 3.5 Reference time of template-based GRIB2 files (1.2.0, proposal)

> **Proposal.** The rule was agreed for water-level files; this section extends it to currents.

It applies to every template-based GRIB2 file (section 3.3) that this project generates, in `grib2`
and `grib2-waterlevel` sources. A file served directly by another publisher (today the BSH
currents) has whatever that publisher writes, and separation grids (section 10) have no run.

- Unless the run is unknown (below), section 1 of every message holds the reference time of the
  model run that produced the values: its nominal cycle or analysis time, where the forecast starts,
  not the start of a nowcast or hindcast before it. The significance of reference time (octet 12) is
  `1` (start of forecast) or `0` (analysis).
- It is never the time the file was cut, written or uploaded.
- Forecast times count from the reference time, so a file does not have to start at step 0.
- For a daily bulletin that is the start of its first forecast day, 00:00 UTC, also when it was
  computed the evening before and when the first value is an hourly mean stamped 00:30. Lead times
  may then be in minutes.
- A producer that cannot establish the run (today BAL, and the other CMEMS files when their run
  cannot be confirmed) writes significance `255` (missing). Until it writes lead times in minutes, a
  producer may do the same for files that need them (today the IBI and MED currents). The reference
  time is then only the base for the forecast times, and a consumer reports no issue time.
- A file never claims a run whose reference time is later than that of the real one.

The catalog carries no run time of a file: `update_check.latest_cycle` describes what the server
has, not a file on disk. A consumer takes the issue time from section 1.

## 4. URL Template Variables

| Variable | Description | Example |
|----------|-------------|---------|
| `{YYYYMMDD}` | Forecast cycle date | `20260703` |
| `{HH}` | Cycle hour | `00` |
| `{hour:03d}` | Forecast hour offset | `024` |

## 5. Update Detection Flow

### SHA-256 Method (Static Sources)
1. Plugin reads `sha256` from the index
2. Computes SHA-256 of the local copy
3. If different → update available

### Expiry Method (Time-Series Sources)
1. Plugin reads `latest_cycle` and `max_age_hours`
2. Compares against last download timestamp
3. If `latest_cycle > last_download` or `now - last_download > max_age_hours` → newer data available

The plugin never needs to hit upstream URLs directly to check for updates — the catalog serves as the authoritative freshness indicator.

## 6. Tag Taxonomy

Standardized tags for the tide/current catalog:

| Tag | Description |
|-----|-------------|
| `harmonic` | XTide/OpenCPN ASCII harmonic constituents |
| `grib2` | GRIB2 gridded forecast fields |
| `utcef` | UTCEF datasets (ZIP container with harmonic current/height stations or, from 1.2.0, a height grid) |
| `global` | Global coverage |
| `regional` | Regional sub-region coverage |
| `gridded` | Gridded/interpolated data model |
| `station-based` | Discrete station locations |
| `forecast` | Forecast/prediction data |
| `static` | Rarely-changing reference data |
| `daily` | Updated daily |
| `community` | Community-contributed data |
| `noaa` | NOAA/NCEP source |
| `chs` | Canadian Hydrographic Service source |
| `non-commercial` | Upstream licence forbids commercial use; check the file's `license` metadata |
| `opencpn` | OpenCPN project source |
| `xtide` | XTide format |
| `ocean-currents` | Ocean current content |
| `water-level` | Water level (sea surface height) content. On a `utcef` source (1.2.0): the file holds a height grid, possibly next to currents |
| `model-datum` | Water level on the model's own reference, not a chart datum |

## 7. Producer

The catalog is generated by `scripts/tide-current/generate_index.py`, which:
1. Auto-discovers collector scripts in `scripts/tide-current/sources/*.py`
2. Runs each collector, captures JSON output
3. Validates schemas (per source type) and merges into the final index
4. Cross-checks water-level sources against the other sources (section 9.5)
5. Adds a new collector to add a new data source

## 8. Consumer

The [SignalK Tidal Currents](https://github.com/marcelrv/signalk-tidal-currents) plugin fetches this catalog to:
- Display available data sources in a download UI with coverage map
- Verify downloaded file integrity via SHA-256
- Detect new forecast cycles via expiry mechanism
- Filter/group sources by `source`, `type`, and `tags`

## 9. Water-level sources (`grib2-waterlevel`)

A water-level source is a separate source, never extra files inside the `grib2` currents source:
a consumer that predates this type must not download these files as currents. Its `id` is
`<currents source id>_waterlevel`.

### 9.1 Fields

On top of the usual source fields (section 3; `update_check` is the same as the currents
source's, except that `latest_cycle` may be left out when the water-level files come from
another run or publisher than the currents, e.g. BSH):

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `quantity` | String | Yes | `"water_level"` |
| `units` | String | Yes | `"m"` |
| `currents_source_id` | String | Yes | `id` of the `grib2` source whose regions these files share a grid with |
| `vertical_datum` | String | No | Default for files without their own value (section 9.2) |
| `datum_method` | String | No | Default for files without their own value |

File entries are template-based files (section 3.3) with one GRIB2 file per region (one message
per hour; discipline 10, category 3, parameter 1). Their reference time follows section 3.5
(1.2.0, proposal). On top of the template fields:

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `currents_region_id` | String | Yes | `region_id` of the file in `currents_source_id` on the same grid |
| `vertical_datum` | String | See below | Reference level of the values |
| `datum_method` | String | See below | How the values were put on that reference |
| `datum_conversions` | Array | No | Advertised conversions to other datums (section 10) |
| `datum_validated` | Boolean | No | `true` when the method of this file passed tide-gauge validation: its region, the provider's field and the model version, grid and datum offset recorded in the validation report (`datums/validation/ofs_waterlevel.json` for NOAA OFS). Only on a file whose datum is a chart datum (`lat`, `mllw`, `chs_cd`, `lwd`, `bscd2000`); defaults to `false` when omitted |

**`datum_validated` on a forecast file.** A forecast file is new every cycle, so the flag can't
be bound to a `sha256` as on a separation grid (section 10). It covers the method instead: the
producer writes a file only from a cycle whose model version, grid and datum offset are those that
passed, and a pass holds for at most a year after its validation window. When they change, the
file is no longer refreshed (it stays at its last validated cycle and goes out of date, see its
reference time, section 3.5) until the region is validated again.

**Resolution.** A file's datum is its own `vertical_datum`, else the source's. The same holds for
`datum_method`. If a value is missing in both places the file is invalid: there is no default.
A file's value always wins over the source default. A source dropped for any of the rules below
is dropped alone; no other source is affected.

**File name (R1).** The datum is part of the file name: the last path segment of the
`url_template` is exactly `<region_id>_wl_<tag>.grb2` where `<tag>` is the tag of the resolved
datum (table below), e.g. `ibi_galicia_wl_native.grb2`. `region_id` and `currents_region_id` are
each unique within a source, and `currents_region_id` equals `region_id` (the file is on the
currents grid of the same region). Every file carries a `boundary_geometry` (Polygon or
MultiPolygon). A producer that changes a region's datum publishes a new file name.
A consumer refuses a file whose name tag and datum disagree.

### 9.2 Vertical datums

| `vertical_datum` | File tag | S-100 vertical datum | Meaning |
|---|---|---|---|
| `model_native` | `native` | none (not a chart datum) | The model's own level as published (above the geoid, a model mean sea surface or a local model datum) |
| `msl` | `msl` | meanSeaLevel | Mean sea level |
| `lat` | `lat` | lowestAstronomicalTide | Lowest astronomical tide |
| `mllw` | `mllw` | meanLowerLowWater | US chart datum |
| `chs_cd` | `cd` | Canadian chart datum (local) | CHS chart datum |
| `igld85` | `igld85` | International Great Lakes Datum 1985 (local) | Height system of the Great Lakes gauges and charts |
| `lwd` | `lwd` | Great Lakes Low Water Datum (local) | Great Lakes chart datum: a fixed IGLD 1985 height per lake |
| `bscd2000` | `bscd2000` | balticSeaChartDatum2000 | Baltic Sea Chart Datum 2000 (IHO chart datum 44), the chart datum of most Baltic charts (each country's realisation of EVRS, e.g. RH2000, N2000, EH2000) |

A consumer that meets a datum it does not know refuses the file.

| `datum_method` | Meaning | Allowed with |
|---|---|---|
| `raw` | As the model writes it, no change | `model_native` only |
| `model_mdt` | Model level minus the model's static mean dynamic topography | `msl` |
| `model_mean` | Model level minus a model mean of at least one year | `msl` |
| `provider_field` | The provider's own converted field | `msl`, `mllw`, `lwd` |
| `official_grid` | An official separation grid was applied | `msl`, `lat`, `mllw`, `chs_cd`, `igld85`, `lwd` |
| `tide_model_grid` | Gauge-scaled tide-model separation | `lat` |
| `gauge_offsets` | The offset of the model level from the datum, measured at tide gauges and spread over the grid (no official or tide-model surface) | `bscd2000` |

`model_native` goes with `raw` and nothing else. Most published files are
`model_native` / `raw`.

### 9.3 Consumer rules

- A `model_native` or `msl` level is for display and validation only. It is **not a chart datum**:
  never add it to charted depths. Only `lat`, `mllw`, `chs_cd` (and `lwd` for the Great Lakes,
  `bscd2000` for the Baltic) files may be used as a depth reference, and only by a consumer that
  has decided to.
- Never mix datums: do not combine, average or fall back between files of different datums or
  producers.
- Convert between datums only through an advertised separation (section 10), never by
  combining two files.
- A consumer that uses a water-level file as a depth reference should require
  `datum_validated: true` on it (or on the separation it converts through), and never use a
  forecast older than its cycle.
- Ignore a source or file of an unknown type or datum.

### 9.4 Example

```json
{
  "id": "cmems_ibi_waterlevel",
  "source": "copernicus",
  "type": "grib2-waterlevel",
  "quantity": "water_level",
  "units": "m",
  "currents_source_id": "cmems_ibi",
  "name": "Water Level Forecasts — Iberia/Biscay/Gibraltar (Copernicus Marine CMEMS IBI)",
  "description": "Gridded water level forecasts ... Model level, NOT chart datum: do not add it to charted depths ...",
  "contributor": "Copernicus Marine Service / Mercator Ocean International",
  "url": "https://data.marine.copernicus.eu/product/IBI_ANALYSISFORECAST_PHY_005_001/description",
  "tags": ["grib2", "regional", "gridded", "forecast", "copernicus", "water-level", "model-datum"],
  "vertical_datum": "model_native",
  "datum_method": "raw",
  "region": { "name": "...", "bounding_box": { "...": 0 }, "boundary_geometry": { "type": "MultiPolygon", "coordinates": [] } },
  "update_check": { "method": "expiry", "max_age_hours": 24, "last_checked": "2026-12-15T13:34:33Z" },
  "files": [
    {
      "region_id": "ibi_galicia",
      "currents_region_id": "ibi_galicia",
      "name": "NW Iberia / Galicia (Rias Baixas) (water level)",
      "description": "Water level forecast on the same grid as the surface currents of this region. ...",
      "boundary_geometry": { "type": "Polygon", "coordinates": [] },
      "type": "forecast",
      "url_template": "https://github.com/marcelrv/signalk-router-data/releases/download/ibi-currents-latest/ibi_galicia_wl_native.grb2",
      "forecast_hours": [0],
      "cycle_hours": ["15"],
      "vertical_datum": "model_native",
      "datum_method": "raw"
    }
  ]
}
```

### 9.5 Validation by the producer

`generate_index.py` drops a water-level source (and reports it) if any of these fail; currents
sources are never dropped or changed because of it:

- `quantity`, `units`, `currents_source_id` present and valid; every file has `region_id` (unique
  in the source), `currents_region_id`, `url_template`.
- The resolved datum and method exist, are in the vocabulary, and form an allowed pair; the file
  name tag matches the resolved datum.
- `currents_source_id` is a `grib2` source in the index and every `currents_region_id` is a region
  of it.
- Every `datum_conversions` entry resolves (section 10).
- `datum_validated`, when present, is a Boolean, and `true` only on a chart datum (section 9.1).
- Source ids are strings. A duplicate id drops the water-level source (also when its
  `currents_source_id` is shared by two sources), never the currents source.

A source dropped by any of these rules is reported and `generate_index.py` then exits 1, so the
index workflow fails and no index is committed until the problem is fixed.

## 10. Datum conversions and separation sources (`grib2-datum-separation`)

A water-level file can advertise how to express its level against another datum.

**Sign convention.** A separation is the height of `from_datum` above `to_datum`, in metres, so

    level_to = level_from + separation

(for example MSL above LAT is positive, so a level against LAT is the level against MSL plus the
separation).

**`model_native` separations.** A separation `from_datum: model_native` takes the model's level as
published all the way to `to_datum`, including the model's own step to mean sea level (for CMEMS,
minus the static mean dynamic topography, separation = MSL−LAT − MDT, or, where that MDT does not
match the model's mean level, minus the model's own mean over whole years of monthly means,
separation = MSL−LAT − mean). Apply it to the raw level,
never to a level already reduced to MSL. A `gauge_offsets` separation (CMEMS BAL to `bscd2000`)
is the model level's offset from the datum measured at tide gauges, so it too applies to the raw
level only. It has no value in waters whose charts are not known to be on that datum (Russian
waters, the Lithuanian coast and German waters for BSCD2000); Norwegian water north of the Hvaler
islands keeps a value although its charts are on LAT, because LAT lies below BSCD2000 there, so the
level reads less water than the chart's. Its its `datum_validated` lapses 18 months after
the end of the gauge window the offsets were fitted on, or of its validation window if that ended earlier (as of the
next index build, at most a week later): post-glacial land uplift keeps moving the gauges against the
model level.

A `grib2-datum-separation` source has `quantity: "datum_separation"`, `units: "m"`, and static
files (section 3.3, "Static File") with these extra fields:

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `region_id` | String | Yes | The region whose water-level file this grid belongs to |
| `from_datum` | String | Yes | Datum of the level to convert from |
| `to_datum` | String | Yes | Datum of the result |
| `datum_method` | String | Yes | How the separation was derived: a method allowed (section 9.2) for `from_datum` or for `to_datum`, never `raw`. A `model_native` end is allowed: each grid belongs to one region's model grid |
| `datum_validated` | Boolean | No | `true` when this exact grid (matching `sha256`) passed tide-gauge validation (`datums/validation/<source id>.json`, e.g. `lat_separation.json`); defaults to `false` when omitted |

Each file is one GRIB2 message on the same grid as the water-level file that points to it.
`from_datum` and `to_datum` differ, and a source has at most one grid per `region_id`, `from_datum`
and `to_datum`.

**File name (R2).** `filename` is exactly `<region_id>_sep_<from tag>_<to tag>_<hash>.grb2`, with
the tags of `from_datum` and `to_datum` from section 9.2 and `<hash>` the first 12 hex digits of
the file's `sha256`, e.g. `ibi_galicia_sep_native_lat_aafd41fbaf3e.grb2`. The last path segment of
`url` is `filename`. A consumer refuses a grid whose name and `from_datum`/`to_datum` disagree, as
for R1. `generate_index.py` drops a separation source with a file that breaks R2.

A water-level file points to a grid with `datum_conversions`:

```json
"datum_conversions": [
  { "to_datum": "lat", "source_id": "<separation source id>", "region_id": "<region id>" }
]
```

Rules: the pointer resolves to a grid of that source and region; the grid's `from_datum` equals
the file's resolved `vertical_datum`; the grid's `to_datum` equals the entry's `to_datum`; the
entry's `region_id` equals the file's own `region_id` (a file points only at the grid of its own
region); the
entry's `to_datum` differs from the file's datum; no two entries of one file have the same
`to_datum`. A consumer converts only through an advertised separation, and only while the two
files' grids are the same (first grid point, increments, `Ni`, `Nj`); a grid that no longer
matches the water-level file is ignored. The index publishes one separation source per target
datum, so a consumer that knows only LAT never meets a grid to another datum:
`lat_separation`, grids to `lat` for the CMEMS IBI, NWS and MED regions and the RWS DCSM-FM
regions (from `model_native`), and the STOFS regions (from `msl`); and `bscd2000_separation`,
grids to `bscd2000` for the CMEMS BAL regions (from `model_native`).
