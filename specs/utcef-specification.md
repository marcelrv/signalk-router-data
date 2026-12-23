# Unified Tidal and Current Exchange Format (UTCEF) Specification

> **Status: `1.2.0` is a draft.** The released version is `1.1.0`. Everything marked `1.2.0` may
> still change until the version is released. Until then no
> published file declares `schema_version` `1.2.0`.

*   **Format Name:** Unified Tidal and Current Exchange Format (UTCEF)
*   **File Extension:** `.utcef` (e.g., `north_sea_delta.utcef`)
*   **Container / Distribution:** A `.utcef` file **is itself a standard ZIP archive** (PKZIP, DEFLATE compression) — the same "zip-with-a-known-inside" approach used by `.apk`, `.docx`, `.jar` and `.odt`. It contains a **primary UTF-8 JSON payload member** whose name is `<basename>.json` (e.g. `north_sea_delta.utcef` contains `north_sea_delta.json`), and from `1.2.0` optionally **additional members** (see below). Because it is an ordinary ZIP, it opens on virtually any computer by simply renaming the extension to `.zip`. Consuming engines extract the first `*.json` member and parse the JSON payload described below.
    *   **Reader robustness:** engines SHOULD detect the container by leading **magic bytes** (`50 4B` = ZIP) rather than by extension, and MAY additionally accept an uncompressed `.utcef` (raw JSON, first byte `{`) or the deprecated gzip form `.utcef.gz` (magic `1F 8B`) for backward compatibility.
    *   **Additional members (`1.2.0+`):** The primary member MUST be the first `*.json` entry in the ZIP central directory; `1.0`/`1.1` engines read only that one. Every additional member MUST be declared in the primary member's `metadata.members` (§4.3). Engines MUST ignore members that are not declared or whose `content` they do not know, and MUST be able to use the primary member without reading any other. Engines SHOULD read an additional member only when its content is asked for. The uncompressed and gzip forms cannot carry additional members.
*   **MIME Type:** `application/utcef+zip` (the payload member is `application/json`)
*   **Underlying Syntax:** JSON (RFC 8259) / GeoJSON (RFC 7946), packaged in a ZIP (PKWARE APPNOTE / ISO/IEC 21320-1) container

---

## 1. Introduction & Design Goals

The **Unified Tidal and Current Exchange Format (UTCEF)** is an open, machine-readable, lightweight format designed to store and exchange both static and dynamic tidal data. 

To bridge the gap between historical tabular lookup data and modern astronomical predictions, UTCEF supports three distinct prediction paradigms in a single file:
1.  **`relative_time_offset`**: Traditional "tidal stream panel" lookup tables (tidal diamonds) relative to a reference port's High Water.
2.  **`harmonic_constituents_currents`**: Complete 2D vector coordinates ($u$ and $v$ parameters) allowing full on-the-fly mathematical current velocity predictions.
3.  **`harmonic_constituents_heights`**: Astronomical harmonic parameters enabling on-the-fly water level (tide height) predictions, fully replacing legacy files like XTide `.tcd`.

From `1.2.0`, tide heights on a regular grid can be stored compactly as a **height grid** (§5.4), next to the currents of the same region in one file.

To maintain strict compatibility with GIS ecosystems, the file uses a wrapped GeoJSON architecture. Geographic parsing libraries can read the payload as standard GeoJSON, while marine prediction engines can leverage the custom mathematical properties nested within.

---

## 2. Schema Versioning

UTCEF separates the version of the data file's structural layout from the version of the database's scientific values:

*   **`schema_version` (Semantic Versioning 2.0.0):** Declared in the top-level metadata.
    *   **Major updates (e.g., `1.0.0` to `2.0.0`)** denote breaking structural changes (e.g., key removals, changed data types). Consuming engines must reject unsupported major versions to prevent parser crashes.
    *   **Minor updates (e.g., `1.0.0` to `1.1.0`)** denote backward-compatible expansions (e.g., new optional fields).
    *   **Patch updates (e.g., `1.0.0` to `1.0.1`)** denote purely administrative metadata updates.
*   **`dataset_version`:** A unique identifier denoting the scientific revision of the underlying data points, updated whenever hydrographic surveys or model predictions are re-run.

---

## 3. Top-Level Structure

The primary member of every UTCEF file is a single JSON object containing two main keys (an additional height grid member has `height_grid` instead of `dataset`, §5.4):

```json
{
  "metadata": {
    "schema_version": "1.1.0",
    "dataset_version": "2026.07.03",
    ...
  },
  "dataset": {
    "type": "FeatureCollection",
    "features": [ ... ]
  }
}
```

---

## 4. Key Schema References

### 4.1 The `metadata` Block

| Key | Type | Required | Description |
| :--- | :--- | :---: | :--- |
| `schema_version` | String | **Yes** | Standard SemVer for structural tracking (e.g., `"1.1.0"`). |
| `dataset_version` | String | **Yes** | Database content release tag. |
| `last_updated` | String | **Yes** | ISO 8601 UTC timestamp of creation/revision. |
| `title` | String | **Yes** | Descriptive name for user interfaces. |
| `description` | String | No | A short summary of the dataset scope. |
| `region` | Object | **Yes** | Geographic bounds including name and a 4-value bounding box `[min_lon, min_lat, max_lon, max_lat]`. |
| `data_sources` | Array | **Yes** | List of source organizations, agencies, or models (e.g., FES2014, UKHO). |
| `copyright` | String | **Yes** | Legal copyright/attribution statement. |
| `license` | String | **Yes** | Data-sharing terms (e.g., `"CC-BY-4.0"`, `"Proprietary"`). |
| `catalog` | Object | No | Optional, non-normative hints for catalog builders (ignored by prediction engines): `source` (provider code, e.g. `"noaa"`), `contributor`, `url` and `tags` for the generated catalog entry. Used by `scripts/tide-current/sources/utcef_regions.py`; absent → the collector's historical FES2014 defaults apply. |
| `grid` | Object | No | Optional, non-normative regular-grid descriptor (`1.1.0+`): `{ "lon0", "lat0", "dlon", "dlat", "nx", "ny" }`, declaring that all `harmonic_constituents_currents` features lie on the regular geographic lattice `lon = lon0 + i * dlon`, `lat = lat0 + j * dlat` for integer `0 <= i < nx`, `0 <= j < ny` (gaps allowed for land/masked cells; `dlon > 0`, `dlat > 0`, integer `nx >= 1`, `ny >= 1`). Consuming engines MAY ignore it; S-111/S-104 writers and engines MAY use it for direct regular-grid output (data coding format 2) or faster spatial lookups. |
| `members` | Array | No | Additional members of the container (`1.2.0+`), see §4.3. Only in the primary member. |
| `content` | String | No | Kind of document (`1.2.0+`). `"height_grid"` for a height grid document (§5.4), where it is required; absent otherwise. |

### 4.2 Feature Identity & Properties Block (`dataset.features[i]`)

A UTCEF feature represents a single observation point. Its core parsing behavior is determined by the `prediction_method` parameter.

**Station identity.** The top-level GeoJSON **`Feature.id`** (a sibling of `geometry` and `properties`) is the **canonical, globally unique station identifier** and is **required**. All cross-references between features (e.g. a `reference_port`) resolve against `Feature.id`. The legacy `properties.station_id` is retained only as an **optional alias**; when both are present they MUST be identical.

**Direction convention.** Every bearing in a UTCEF file — current set (`direction`), flood/ebb axes, etc. — is expressed in **degrees true (°T)**, measured clockwise from true north (`0°` = N, `90°` = E), never magnetic.

| Key | Type | Required | Description |
| :--- | :--- | :---: | :--- |
| `station_id` | String | No | Optional alias of `Feature.id`; if present, MUST equal `Feature.id`. |
| `station_name` | String | No | Localized station name. |
| `prediction_method` | String | **Yes** | Must be one of: `relative_time_offset`, `harmonic_constituents_currents`, or `harmonic_constituents_heights`. |
| `representative_area` | Object | No | A standard GeoJSON `Polygon` mapping the geographical boundary where this station's predictions are highly valid. |

### 4.3 Additional Members (`metadata.members`, `1.2.0+`)

One object per additional member:

```json
"members": [
  {
    "name": "wadden_dcsm_hd.heights.json",
    "content": "height_grid",
    "sha256": "<hex SHA-256 of the uncompressed member>",
    "size_bytes": 5012345,
    "summary": {
      "chart_datum": "LAT",
      "datum_method": "official_grid",
      "nodes": 29888,
      "bbox": [4.545, 52.8795, 7.35, 53.721]
    }
  }
]
```

| Key | Type | Required | Description |
| :--- | :--- | :---: | :--- |
| `name` | String | **Yes** | Exact name of the ZIP entry. A plain file name (no `/`, `\` or `..`), unique in the file, ending in `.json`. A height grid SHOULD be named `<basename>.heights.json`. |
| `content` | String | **Yes** | Kind of content. `1.2.0` defines only `"height_grid"` (§5.4). |
| `size_bytes` | Integer | **Yes** | Size of the uncompressed member. An engine SHOULD stop inflating beyond this size and reject the member. |
| `sha256` | String | No | Hex SHA-256 of the uncompressed member. |
| `summary` | Object | For `height_grid` | `chart_datum`, `datum_method`, `nodes` (number of nodes) and `bbox` (`[min_lon, min_lat, max_lon, max_lat]` of the nodes), so that an engine can list the coverage without inflating the member. `chart_datum`, `datum_method` and `nodes` MUST equal the member's; `bbox` MUST contain every node and exceed the node extent by at most 0.01° on any side. When the member has no single `datum_method` (§5.4), the summary has none either. The member is authoritative. |

A primary member with `members` declares `schema_version` `1.2.0` or later.

A declared member that is missing or invalid (including a wrong size or `sha256`) makes only that member unusable, not the file.

---

## 5. Prediction Method Specifications & Mathematical Formulations

### 5.0 Common Conventions (Normative)

The following conventions apply to **all** harmonic prediction methods (§5.2, §5.3, §5.4) and MUST be honored by consuming engines. Ignoring them produces predictions shifted by hours.

*   **Time base:** The astronomical time argument $t$ (every $\omega_i t$ term) is evaluated strictly in **Coordinated Universal Time (UTC)**, as elapsed decimal hours from the astronomical epoch. Local or zone time is never used in the harmonic sum.
    *   **Clarification (`1.2.0`, no change of meaning):** in the formulas below, $V_0(i)$ is the argument at the epoch from which $t$ counts, so $V_0(i) + \omega_i t$ is the argument at the prediction instant. The expressions in $T$, $s$, $h$ and $p$ in this section, evaluated at the prediction instant, already give that sum: an engine that uses them MUST NOT add $\omega_i t$ again.
*   **Phase lags:** All phase values (`phase_g`, `u_phase_g`, `v_phase_g`) are **Greenwich phase lags** ($g$) — referenced to the Greenwich meridian — in degrees, `0°`–`360°` (in a height grid: in the unit of `units.phase`). They are *not* local (station-meridian) phase lags. This matches modern global models such as FES2014.
*   **Constituent catalog:** Constituent names (`M2`, `S2`, `K1`, …), their angular frequencies (speeds $\omega_i$), and the astronomical nodal corrections ($f_i$, $V_0(i) + u_i$) conform to the **IHO Standard List of Tidal Constituents** (IHO SP-13; Schureman, *Manual of Harmonic Analysis and Prediction of Tides*, 1958). These are derived internally by the engine and are **not** stored in the file.
    *   **Clarification (`1.2.0`, no change of meaning):** $f_i$ and $u_i$ are evaluated at the prediction instant, not as one value per year. Schureman's hour angle is $T = 15° \cdot \text{UT} + 180°$, so a constituent with an odd multiple of $T$ (e.g. S1, M3) carries an extra 180° when the engine counts $15° \cdot \text{UT}$ from midnight. L2 uses Schureman's $1/R_a$ and $R$, which depend on the lunar perigee: $f(L2) = f(M2) / R_a$ and $u(L2) = u(M2) - R$. Constants fitted with another nodal convention (e.g. Foreman's satellite corrections, as in UTide) do not conform for the constituents where the two differ, notably Q1, MU2, 2N2 and S1.
    *   **Added names (`1.2.0`):** engines that read height grids (§5.4) MUST know these five constituents, which the FES tide atlases use. Producers SHOULD NOT use them in currents features, because `1.0`/`1.1` engines skip names they do not know. $T$, $s$, $h$, $p$ are Schureman's hour angle and mean longitudes; $f$ and $u$ are built from those of M2, K2 and Mf.

        | Name | $V_0 + \omega t$ | $f$ | $u$ |
        | :--- | :--- | :--- | :--- |
        | `EPS2` | $2T - 5s + 4h + p$ | $f(M2)$ | $u(M2)$ |
        | `MKS2` | $2T - 2s + 4h$ | $f(M2) f(K2)$ | $u(M2) + u(K2)$ |
        | `N4` | $4T - 6s + 4h + 2p$ | $f(M2)^2$ | $2 u(M2)$ |
        | `MTM` | $3s - p$ | $f(Mf)$ | $u(Mf)$ |
        | `MSQM` | $4s - 2h$ | $f(Mf)$ | $u(Mf)$ |

        FES's `la2` is written as `LAMBDA2`. The phase convention of FES2014 is that of this section, S1 included. Only the nodal term of `MSF` differs: the FES software uses $u = +u(M2)$, engines of this format $-u(M2)$, a difference of at most about 5 mm in the English Channel. *(Checked against the published FES prediction source, and S1 against 28 NOAA tide gauges: amplitude-weighted mean phase difference -1°.)*
*   **Resampling (producers):** constants taken from a gridded model at a position between its nodes MUST be interpolated as complex amplitudes $A e^{-ig}$, never as amplitude and phase separately. A phase averaged across 0°/360° can point the wrong way.
*   **Direction:** All bearings are **degrees true (°T)**, clockwise from true north.

### 5.1 Method: `relative_time_offset`

Used for traditional hourly lookup tables (tidal diamonds) synced to a primary reference port.

#### Properties Block Additions:
*   **`reference_port`** (String, Required): The `Feature.id` of the reference tide-height station (a `harmonic_constituents_heights` feature) whose High Water this table is offset from.
*   **`hours_relative_to`** (String, Required): Must be `"high_water_at_reference_port"`.
*   **`data_unit_speed`** (String, Required): Typically `"knots"` or `"meters_per_second"`.
*   **`interpolation`** (Object, Required): Selects the interpolation algorithm for intermediate lunar days. Only the **`method`** key is normative and MUST be one of a fixed enum (currently: `"linear_range_ratio"`). Any **`formula`** / `note` string is **documentation-only (non-normative)** — see the security note below.
*   **`tidal_stream_table`** (Array, Required): A 13-item array of hourly entries for relative offset hours `-6` to `+6`. Each entry carries `direction` (set, **degrees true**), `spring_rate`, and `neap_rate` (in `data_unit_speed`).

> **⚠ Security (normative):** The `formula` string is human-readable documentation of the algorithm named by `method`. Consuming engines **MUST NOT** evaluate, `eval()`, or otherwise execute it. Engines implement each `method` enum value natively and reject files whose `method` they do not recognize.

#### Mathematical Formulation for Interpolation (`method: "linear_range_ratio"`):
Consuming applications calculate the current speed ($V_{current}$) on any day by computing the local **Range Ratio** at the reference port:

$$V_{current} = R_{neap} + (R_{spring} - R_{neap}) \times (\text{RangeRatio} - 0.5) \times 2$$

Where:
*   $R_{spring}$ = The hourly `spring_rate` from the table.
*   $R_{neap}$ = The hourly `neap_rate` from the table.
*   $\text{RangeRatio} = \frac{\text{Today's Daily Tidal Range}}{\text{Mean Spring Tidal Range}}$ at the reference port.

---

### 5.2 Method: `harmonic_constituents_currents`

Used for on-the-fly 2D current vector calculation using astronomical tide harmonic constants. All time, phase, and constituent conventions of §5.0 apply.

#### Properties Block Additions:
*   **`data_unit_speed`** (String, Required): Typically `"meters_per_second"`.
*   **`mean_offset`** (Object, Optional): Structural (non-tidal) residual current offset. Contains `u_residual` (eastward, $U_{residual}$) and `v_residual` (northward, $V_{residual}$), both in the unit given by `data_unit_speed`. Each component defaults to `0` when omitted.
*   **`harmonic_constituents`** (Object, Required): Map keyed by constituent name; each value carries the East-West ($u$) and North-South ($v$) amplitude and **Greenwich** phase lag of that constituent (`u_amplitude`, `u_phase_g`, `v_amplitude`, `v_phase_g`).

#### Mathematical Formulation:
To calculate the 2D current vector at epoch $t$ (evaluated in **UTC**, using **Greenwich phase lags** — see §5.0), compute the velocity components $u(t)$ and $v(t)$:

$$u(t) = U_{residual} + \sum_{i} f_i A_{u,i} \cos\big(V_0(i) + u_i + \omega_i t - g_{u,i}\big)$$

$$v(t) = V_{residual} + \sum_{i} f_i A_{v,i} \cos\big(V_0(i) + u_i + \omega_i t - g_{v,i}\big)$$

Where:
*   $t$ = Time in **UTC**, as elapsed decimal hours from the astronomical epoch.
*   $U_{residual}, V_{residual}$ = Mean residual current offsets (eastward and northward) from `mean_offset` (`0` when absent).
*   $A_{u,i}, A_{v,i}$ = Amplitudes of the $i$-th constituent in the $u$ and $v$ directions.
*   $g_{u,i}, g_{v,i}$ = **Greenwich phase lags** (degrees) for the $u$ and $v$ directions.
*   $f_i, \big(V_0(i) + u_i\big), \omega_i$ = Nodal correction factor, Greenwich equilibrium argument, and angular frequency (speed) of constituent $i$, per the IHO constituent catalog (§5.0).

The speed and heading (direction of set, in **degrees true**) are then computed as:

$$\text{Speed} = \sqrt{u(t)^2 + v(t)^2}$$

$$\text{Direction (set)} = \left( 90 - \text{atan2}(v(t), u(t)) \right) \pmod{360}$$

---

### 5.3 Method: `harmonic_constituents_heights`

Used to fully replace standard legacy XTide height files with a single geographic, readable JSON entity. All time, phase, and constituent conventions of §5.0 apply.

#### Properties Block Additions:
*   **`data_unit_height`** (String, Required): Typically `"meters"` or `"feet"`.
*   **`chart_datum`** (String, **Required in `1.1.0+`**; Optional in `1.0.x`, defaulting to `"LAT"`): The vertical reference datum that `mean_sea_level` and all predicted heights $h(t)$ are expressed above. In `1.1.0+` files, it MUST be one of the fixed vocabulary values below, which map one-to-one to the IHO S-100 vertical datum list:

| `chart_datum` | S-100 vertical datum name | S-100 code | Meaning |
| :--- | :--- | :---: | :--- |
| `LAT` | `lowestAstronomicalTide` | `23` | Lowest Astronomical Tide |
| `MLLW` | `meanLowerLowWater` | `12` | Mean Lower Low Water (US charts) |
| `MLW` | `meanLowWater` | `5` | Mean Low Water |
| `MLWS` | `meanLowWaterSprings` | `1` | Mean Low Water Springs |
| `MLLWS` | `meanLowerLowWaterSprings` | `2` | Mean Lower Low Water Springs |
| `MSL` | `meanSeaLevel` | `3` | Mean Sea Level |
| `LOCAL_CD` | `localDatum` | `24` | Local chart datum not listed above (e.g. Canadian Chart Datum, Great Lakes Low Water Datum); describe in `chart_datum_note` |

    *   **Compatibility rule:** The fixed vocabulary is normative for `1.1.0+` files: writers MUST always set `chart_datum` explicitly from the table above and engines MUST NOT silently default a missing or unknown value. For `1.0.x` files, an omitted `chart_datum` SHOULD default to `"LAT"`, and legacy free-text values (such as `"CD"`) MAY be preserved as written or treated as `"LOCAL_CD"`.
*   **`chart_datum_note`** (String, Optional, `1.1.0+`): Human-readable description of a local datum definition (recommended when `chart_datum` is `"LOCAL_CD"`).
*   **`mean_sea_level`** (Number, **Required in `1.2.0+`**): The height $H_0$ of the mean level above `chart_datum`, positive up, in the unit given by `data_unit_height`. `1.0`/`1.1` files use the property without listing it here; when it is absent from such a file, the height above `chart_datum` is unknown.
*   **`harmonic_constituents`** (Object, Required): Map keyed by constituent name; each value carries the elevation `amplitude` and **Greenwich** phase lag `phase_g` of that constituent.

#### Mathematical Formulation:
To calculate the water height $h(t)$ above the Chart Datum at epoch $t$ (evaluated in **UTC**, using **Greenwich phase lags** — see §5.0):

$$h(t) = H_{0} + \sum_{i} f_i A_i \cos\big(V_0(i) + u_i + \omega_i t - g_i\big)$$

Where:
*   $H_{0}$ = Mean Sea Level (MSL) height offset above the Chart Datum identified by `chart_datum` (defaults to `LAT` when absent in `1.0.x`; required in `1.1.0+`).
*   $A_i$ = Elevation amplitude of constituent $i$.
*   $g_i$ = **Greenwich phase lag** of constituent $i$ in degrees.
*   $f_i, \big(V_0(i) + u_i\big), \omega_i$ = Nodal correction factor, Greenwich equilibrium argument, and angular frequency of constituent $i$, per the IHO constituent catalog (§5.0).

---

### 5.4 Height Grid Document (`content: "height_grid"`, `1.2.0+`)

Harmonic tide heights on the nodes of a regular grid, stored in columns: one array per quantity instead of one GeoJSON feature per point. All conventions of §5.0 apply, and the prediction is that of §5.3.

A height grid is normally an additional member of the region's currents file. It MAY also be the primary member of a heights-only file. That primary member then also has `"dataset": {"type": "FeatureCollection", "features": []}`, so that an engine that does not know height grids finds an empty dataset, and no `members`. A file holds at most one height grid; different datum surfaces go in one grid, through `datum_sources`.

Example, shortened to three nodes:

```json
{
  "metadata": {
    "schema_version": "1.2.0",
    "content": "height_grid",
    "dataset_version": "2027.01.05",
    "last_updated": "2027-01-05T10:00:00Z",
    "title": "Dutch Wadden Sea - Tide Heights",
    "region": { "name": "Dutch Wadden Sea", "bbox": [4.545, 52.8795, 4.5525, 52.884] },
    "data_sources": [ { "name": "Rijkswaterstaat / Deltares DCSM-FM" } ],
    "copyright": "...",
    "license": "CC-BY-4.0",
    "vertical": {
      "chart_datum": "LAT",
      "chart_datum_note": "NLLAT2018 (NSGI)",
      "datum_method": "official_grid"
    },
    "fit": {
      "record": "2026-11-06/2027-01-04",
      "fitted": ["M2", "S2"],
      "inferred": { "K2": "S2" }
    }
  },
  "height_grid": {
    "grid": { "lon0": 4.545, "lat0": 52.8795, "dlon": 0.0075, "dlat": 0.0045, "nx": 375, "ny": 188 },
    "units": { "height": "millimeters", "phase": "decidegrees" },
    "i": [0, 1, 1],
    "j": [0, 0, 1],
    "mean_sea_level": [1012, 1015, 1019],
    "constituents": {
      "M2": { "amplitude": [650, 648, 655], "phase_g": [1583, 1579, 1590] },
      "S2": { "amplitude": [201, 200, 203], "phase_g": [2214, 2210, 2222] },
      "K2": { "amplitude": [55, 54, 55], "phase_g": [2214, 2210, 2222] }
    },
    "flags": [0, 0, 1]
  }
}
```

#### `metadata`

The keys required by §4.1, `content`, and:

| Key | Type | Required | Description |
| :--- | :--- | :---: | :--- |
| `vertical.chart_datum` | String | **Yes** | Datum of all heights in the grid: `LAT`, `MLLW` or `MSL` (§5.3). Other datums of §5.3 are not allowed for height grids in `1.2.0`, and `MSL` only when one of the catalog's `msl` methods applies: a tide atlas without a datum surface cannot be written as a height grid. One datum per grid. |
| `vertical.chart_datum_note` | String | No | Name of the datum realisation or surface. |
| `vertical.datum_method` | String | See below | How the datum was applied: a `datum_method` of the tide/current catalog specification (§9.2 there), e.g. `official_grid` or `tide_model_grid`. The pair of datum and method MUST be one allowed there, where the datums are written `lat`, `mllw` and `msl`. This also holds for the methods in `datum_sources`. |
| `vertical.datum_sources` | Array | No | For a grid that uses more than one datum surface: objects with `note` and `datum_method` (both required), referenced per node by `height_grid.datum_source`. |
| `vertical.validation` | Object | No | Informative: how the heights compare with observations or an official prediction (reference, period, number of gauges, statistics). |
| `fit` | Object | No | Informative: `record` (`<start>/<end>` date of the analysed series), `fitted` constituents, `inferred` constituents with their reference, and `checked` (`<start>/<end>`), the period of the accuracy check below when there is no `record`. |

`vertical.datum_method` is required when there are no `datum_sources` or they all have the same method, which it then equals. When their methods differ it MUST be absent, and the method of a node is that of its datum source.

An engine MUST take the datum, its method and the units from this document, never from the file name or a catalog. It MUST reject a grid with a missing or unknown `chart_datum` or unit, with a node whose datum method (that of the grid or of its datum source) is missing or unknown, with a `datum_source` index outside `datum_sources`, or with node arrays of different lengths.

#### `height_grid`

`N` is the number of nodes; every array below has length `N`, in the same node order.

| Key | Type | Required | Description |
| :--- | :--- | :---: | :--- |
| `grid` | Object | **Yes** | The lattice, with the keys and rules of `metadata.grid` (§4.1): node position `lon = lon0 + i * dlon`, `lat = lat0 + j * dlat`. Independent of `metadata.grid`, which describes only currents features. |
| `units` | Object | **Yes** | `height`: `"millimeters"`, for `mean_sea_level`. `amplitude` (optional): `"millimeters"` (the default) or `"tenths_of_millimeters"`, for every `amplitude` array. `phase`: `"decidegrees"` (0.1°). No other values in `1.2.0`. An amplitude above 3.2767 m in tenths of a millimetre does not fit a signed 16-bit integer. |
| `i`, `j` | Array of Integer | **Yes** | Lattice index of each node, `0 <= i < nx`, `0 <= j < ny`. Each pair occurs once. Lattice positions that are not listed have no data. |
| `mean_sea_level` | Array of Integer | **Yes** | $H_0$ per node: height of the mean level above `chart_datum`, positive up. |
| `constituents` | Object | **Yes** | Per constituent name: `amplitude` (>= 0) and `phase_g` (Greenwich phase lag, `0` to `3599`; a phase that rounds to 3600 is written as `0`). An amplitude of `0` means the constituent does not contribute at that node. |
| `datum_source` | Array of Integer | With `datum_sources` | Index into `vertical.datum_sources`. |
| `flags` | Array of Integer | No | Bit 0 (value `1`): the node dries and carries the tide of a nearby channel, so its low waters can be below the ground. Engines MUST ignore bits they do not know. |

#### Prediction

$h(t)$ of §5.3 per node, after converting to metres. The result is the **astronomical tide** above `chart_datum`, without surge or other weather effects. An engine that does not know a constituent name reports it, and MUST NOT offer the grid when the amplitudes of all the constituents it does not know add up to more than 2 mm at any node.

A height grid has **no model run and no issue time**. `last_updated` and `fit.record` describe the dataset; an engine MUST NOT present them as a forecast issue time or use them to judge staleness.

An engine that interpolates between nodes MUST interpolate predicted heights (or, equivalently, the complex amplitudes), not amplitudes and phases separately, and MUST NOT interpolate between nodes with a different `datum_source`; it uses the nearest corner of the cell there. Where a corner has no node, it uses the remaining corners or the nearest of them. *(In the English Channel, neighbouring nodes on the French and the tide-model surface differ by 0.69 m in the median and at most 1.48 m; 5 % of the interpolation cells are mixed.)*

An engine MUST NOT offer a height at a position unless a node lies within `dlon` of it in longitude and `dlat` in latitude. A producer writes only nodes that are water in the source model, not values the source extrapolated over land.

#### Accuracy (normative)

Two limits, on the largest absolute difference in $h(t)$ at any node, both at every hour from the start of the fitted record until at least one year after its end. For constants that were not fitted to a time series (e.g. a tide atlas) it is a period of two consecutive years, chosen by the producer and written in `fit.checked`, and "fit" means the unrounded source constants.

*   **Engine against file, 5 mm:** a prediction by an engine differs by at most 5 mm from the formula of §5.3 evaluated on the values in the file, with $V_0$, $f$ and $u$ of §5.0. This covers the astronomy and the decoding, before any rounding for output.
*   **File against fit, 10 mm:** the prediction from the values in the file differs by at most 10 mm from the producer's full, unrounded harmonic fit. This covers rounding **and** every constituent the producer left out. 10 mm is the resolution of S-104 water levels.

To stay well within the second limit, a producer SHOULD write every fitted and inferred constituent wherever its rounded amplitude is not zero, without a further cut-off. *(Measured on the DCSM-FM fits of the Wadden Sea and the Delta, 20 constituents, 11,133 sampled nodes, hourly over 2026-2027: at most 5.4 and 6.4 mm this way. Leaving out amplitudes below 2 mm gives up to 9.9 and 15.5 mm, below 5 mm up to 21.6 and 53.0 mm. The 2 mm cut-off saves less than 3 % of the size.)*

A source with many constituents SHOULD use amplitudes in `tenths_of_millimeters`, because the rounding of every constituent adds up. *(Measured on 34 FES2014 constituents in the English Channel, M2 up to 4.25 m, 3,736 sea nodes, hourly over 2026-2027: at most 9.0 mm with amplitudes in 1 mm and 5.1 mm with 0.1 mm, for a third more compressed size.)*

These limits say how well the file reproduces the fit, not how well the fit agrees with observed water levels; see `vertical.validation` for that.

---

## 6. Complete `.utcef` Reference File Implementation

Below is a structurally complete `.utcef` implementation demonstrating how all three methods cleanly coexist within a single standardized spatial database.

```json
{
  "metadata": {
    "schema_version": "1.1.0",
    "dataset_version": "2026.07.03",
    "title": "UTCEF Validation Dataset - Southern North Sea Delta",
    "description": "Unified database illustrating three distinct tidal prediction methodologies in a single file schema.",
    "last_updated": "2026-07-03T11:45:00Z",
    "region": {
      "name": "Netherlands SW Delta & Approaches",
      "bbox": [3.1024, 51.1256, 4.8951, 53.4851]
    },
    "data_sources": [
      {
        "name": "Rijkswaterstaat Hydrographic Service",
        "url": "https://www.rijkswaterstaat.nl"
      },
      {
        "name": "FES2014 Global Tidal Model",
        "details": "Processed derivative coordinates used for validation"
      }
    ],
    "copyright": "Copyright © 2026 OceanData Project.",
    "license": "CC-BY-4.0"
  },
  "dataset": {
    "type": "FeatureCollection",
    "features": [
      {
        "type": "Feature",
        "id": "NL_02_BG",
        "geometry": {
          "type": "Point",
          "coordinates": [3.68437, 51.65315]
        },
        "properties": {
          "station_name": "Brouwershavensche Gat 02",
          "prediction_method": "relative_time_offset",
          "reference_port": "NL_PORT_VLI",
          "hours_relative_to": "high_water_at_reference_port",
          "data_unit_speed": "knots",
          "interpolation": {
            "method": "linear_range_ratio",
            "formula": "rate = neap_rate + (spring_rate - neap_rate) * (range_ratio - 0.5) * 2",
            "note": "The 'formula' field is informational only. Consuming engines MUST NOT execute this string; they implement calculations natively based on the 'method' key."
          },
          "representative_area": {
            "type": "Polygon",
            "coordinates": [
              [
                [3.50, 51.75],
                [3.85, 51.75],
                [3.85, 51.55],
                [3.50, 51.55],
                [3.50, 51.75]
              ]
            ]
          },
          "tidal_stream_table": [
            {"hour": -6, "direction": 296, "spring_rate": 1.4, "neap_rate": 0.7},
            {"hour": -5, "direction": 294, "spring_rate": 0.6, "neap_rate": 0.1},
            {"hour": -4, "direction": 123, "spring_rate": 0.2, "neap_rate": 0.5},
            {"hour": -3, "direction": 117, "spring_rate": 0.8, "neap_rate": 0.8},
            {"hour": -2, "direction": 115, "spring_rate": 1.0, "neap_rate": 0.9},
            {"hour": -1, "direction": 109, "spring_rate": 1.5, "neap_rate": 1.0},
            {"hour": 0,  "direction": 101, "spring_rate": 1.2, "neap_rate": 0.7},
            {"hour": 1,  "direction": 100, "spring_rate": 0.8, "neap_rate": 0.1},
            {"hour": 2,  "direction": 326, "spring_rate": 0.2, "neap_rate": 0.8},
            {"hour": 3,  "direction": 298, "spring_rate": 1.4, "neap_rate": 1.3},
            {"hour": 4,  "direction": 295, "spring_rate": 1.9, "neap_rate": 1.4},
            {"hour": 5,  "direction": 296, "spring_rate": 1.9, "neap_rate": 1.3},
            {"hour": 6,  "direction": 295, "spring_rate": 1.6, "neap_rate": 1.0}
          ]
        }
      },
      {
        "type": "Feature",
        "id": "NL_03_OFF",
        "geometry": {
          "type": "Point",
          "coordinates": [3.2145, 51.9821]
        },
        "properties": {
          "station_name": "Zeeland Offshore 03",
          "prediction_method": "harmonic_constituents_currents",
          "data_unit_speed": "meters_per_second",
          "mean_offset": {
            "u_residual": 0.012,
            "v_residual": -0.004
          },
          "harmonic_constituents": {
            "M2": {
              "u_amplitude": 0.452, "u_phase_g": 112.4,
              "v_amplitude": 0.121, "v_phase_g": 345.1
            },
            "S2": {
              "u_amplitude": 0.151, "u_phase_g": 145.2,
              "v_amplitude": 0.042, "v_phase_g": 12.3
            },
            "K1": {
              "u_amplitude": 0.052, "u_phase_g": 85.1,
              "v_amplitude": 0.018, "v_phase_g": 264.3
            }
          }
        }
      },
      {
        "type": "Feature",
        "id": "NL_PORT_VLI",
        "geometry": {
          "type": "Point",
          "coordinates": [3.5681, 51.4422]
        },
        "properties": {
          "station_name": "Vlissingen Reference Port",
          "prediction_method": "harmonic_constituents_heights",
          "data_unit_height": "meters",
          "chart_datum": "LAT",
          "chart_datum_note": "NLLAT2018",
          "mean_sea_level": 1.95,
          "harmonic_constituents": {
            "M2": {
              "amplitude": 1.745,
              "phase_g": 105.8
            },
            "S2": {
              "amplitude": 0.512,
              "phase_g": 154.2
            },
            "K1": {
              "amplitude": 0.114,
              "phase_g": 62.4
            }
          }
        }
      }
    ]
  }
}
```

---

## 7. Changelog

*   **`1.2.0`** (draft, not released):
    *   A container may hold additional members, declared in `metadata.members`. The primary member stays the first `*.json` entry, so `1.0`/`1.1` engines keep working.
    *   New height grid document (`content: "height_grid"`, §5.4) with `vertical` and `fit` metadata, and accuracy limits of 5 mm (engine against file) and 10 mm (file against fit).
    *   `mean_sea_level` is now listed in §5.3 and required in `1.2.0+` files.
    *   §5.0 clarifies the Schureman conventions: nodal terms at the prediction instant, the 180° of odd species, and L2. It adds five constituent names used by the FES atlases, and the rule that gridded constants are interpolated as complex amplitudes.
*   **`1.1.0`**:
    *   Defined a fixed S-100 vertical datum vocabulary for `chart_datum` on `harmonic_constituents_heights` features (`LAT`, `MLLW`, `MLW`, `MLWS`, `MLLWS`, `MSL`, `LOCAL_CD`), made `chart_datum` required for `1.1.0+` files (retaining the `"LAT"` default only for `1.0.x` compatibility), and added optional `chart_datum_note`.
    *   Added optional, non-normative `metadata.grid` (`lon0`, `lat0`, `dlon`, `dlat`, `nx`, `ny`) for regular model-grid datasets.
*   **`1.0.0`**: Initial specification.
