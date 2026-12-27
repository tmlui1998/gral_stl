# GRAL Examples for STL

This folder contains four GRAL project copies for comparing short point-source releases:

| Project folder | Sources | Release |
| --- | ---: | --- |
| `1_plume_1_puff` | 1 | One release event |
| `1_plume_2_puffs_t0_t20` | 1 | Two release events, at t=0 s and t=20 s |
| `2_plumes_1_puff_each` | 2 | One event from each source |
| `2_plumes_2_puffs_each_t0_t20` | 2 | Two events from each source, at t=0 s and t=20 s |

Each project has its own `Computation` folder. The files described below are in that folder unless otherwise stated.

## GRAL input files

### `in.dat` — run settings

Controls GRAL's run mode, meteorology input, particle count, buildings, and output options. GRAL reads values by line number; keep the order and line count unchanged.

| Line | Structure / meaning | Current example |
| ---: | --- | --- |
| 1 | Released particles per second | `1001` |
| 2 | Dispersion time [s] | `5` |
| 3 | Run mode: `0` transient, `1` steady state | `0` |
| 4 | Meteorology input selector: `4` means `meteopgt.all` | `4` |
| 5 | Receptor points: `0` no, `1` yes | `0` |
| 6 | Surface roughness [m] | `0.001` |
| 7 | Latitude [degrees] | `25` |
| 8 | Meandering flag, as described in the file comment | `N` |
| 9 | Legacy pollutant label; GRAL 19.01 and later use `Pollutant.txt` | `PM10` |
| 10 | Horizontal concentration slice heights [m], comma separated | `2,4,6,8,10,12,14,16,18` |
| 11 | Vertical grid spacing [m] | `1` |
| 12 | First weather situation to calculate | `1` |
| 13 | Building method and prognostic subdomain size factor | `2,15` |
| 14 | Output flag; `-2` writes building heights | `-2` |
| 15 | Result compression option | `compressed` |
| 16 | Exit behavior | `NoKeyStroke` |
| 17 | Additional ASCII results flag | `ASCiiResults 0` |
| 18 | Adaptive surface roughness maximum [m]; `0` disables it | `0` |
| 19 | Prognostic wind-field radius around sources [m]; `0` disables it | `0` |
| 20 | GRAL Online Functions flag | `1` |
| 21 | AVX512 flag | `0` |
| 22 | Reproducible-results flag | `0` |


### `GRAL.geb` — grid, domain, and source groups

Defines the GRAL grid resolution, counting-grid dimensions, horizontal slices, active source groups, and model-domain bounds.

| Line | Structure / meaning | Current example |
| ---: | --- | --- |
| 1 | Wind-field cell size in X [m] | `9` |
| 2 | Wind-field cell size in Y [m] | `9` |
| 3 | Vertical cell size [m], vertical stretch factor | `2,1.01` |
| 4 | Counting-grid cells in X | `500` |
| 5 | Counting-grid cells in Y | `472` |
| 6 | Number of horizontal slices | `9` |
| 7 | Source-group IDs to calculate | `1,2,` |
| 8 | West border [m] | `240966` |
| 9 | East border [m] | `245466` |
| 10 | South border [m] | `2690919` |
| 11 | North border [m] | `2695167` |

Example:

```text
9
9
2,1.01
500
472
9
1,2,
240966
245466
2690919
2695167
```

### `point.dat` — point-source definitions

Contains two header lines followed by one comma-separated row per point source. The source group connects the point to the matching column in `emissions_timeseries.txt`.

| Field(s) | Structure / meaning |
| --- | --- |
| 1–3 | X, Y, Z coordinates [m] |
| 4 | Base PM10 emission rate [kg/h] |
| 5–7 | Unused fields in this setup |
| 8–10 | Exit velocity [m/s], diameter [m], temperature [K] |
| 11 | Source-group number |
| 12–19 | Particle/deposition parameters |

Example source row:

```text
243212.8,2692566.7,10,72,0,0,0,2,0.2,310.15,1,0,0,3500,0,0,0,0,0
```

### `Pollutant.txt` — pollutant and deposition settings

Selects the pollutant and supplies wet-deposition and decay settings.

| Line | Structure / meaning | Current example |
| ---: | --- | --- |
| 1 | Pollutant name | `PM10` |
| 2 | Wet deposition cW setting | `0` |
| 3 | Wet deposition alphaW setting | `0` |
| 4 | Decay rate for all source groups | `0` |

Example:

```text
PM10
0
0
0
```

### `mettimeseries.dat` — timestamped meteorology

Contains one meteorological record per simulation interval. There is no header.

| Column | Structure / meaning |
| ---: | --- |
| 1 | Day.Month |
| 2 | Hour:minute:second |
| 3 | Wind speed [m/s] |
| 4 | Wind direction [degrees] |
| 5 | Stability class |

Example:

```text
12.06,14:25:00,5.0,180.0,4
12.06,14:25:02,5.0,180.0,4
```

Times are UAE local time. Wind and stability are repeated here because they are the selected conditions for this short simulation.

### `meteopgt.all` — GRAL weather situations

Provides the weather situations that GRAL matches to records in `mettimeseries.dat`. Its first line is a three-value header; the second line labels the data columns.

| Part / column | Structure / meaning | Current example |
| --- | --- | --- |
| Header 1 | Wind measurement height [m] | `10` |
| Header 2 | Direction-sector mode; `0` enables sector randomization on flat terrain | `0` |
| Header 3 | Wind-direction sector width [degrees] | `10` |
| Data 1 | Wind direction sector [degrees] | `180.0` |
| Data 2 | Wind speed [m/s] | `5.0` |
| Data 3 | Stability class | `4` |
| Data 4 | Frequency | `1` |

Example:

```text
10,0,10
Wind direction sector,Wind speed class,stability class, frequency
180.0,5.0,4,1
```

The transient reader matches records by wind speed, direction, and stability. The timestamp is in `mettimeseries.dat`.

### `emissions_timeseries.txt` — timestamped source-group modulation

Has a header. The first two columns are date and time; every remaining column is a source-group number. Each row gives that group's multiplier at the listed time. A factor of `1` applies the full base rate in `point.dat`; `0` turns that group off.

| Column | Structure / meaning |
| --- | --- |
| 1 | `Day.Month` |
| 2 | `Hour` (`HH:MM:SS`) |
| 3 onward | One modulation factor per source group named in the header |

Example:

```text
Day.Month  Hour      1  2
12.06      14:25:00  1  1
12.06      14:25:02  0  0
```

Rows align with `mettimeseries.dat`. The generator creates the short on/off releases from `emissions_at_time_s` in the JSON.

### `emissions###.dat` — hourly modulation per source

The generator writes one file for each source, numbered by source order: source 1 uses `emissions001.dat`, source 2 uses `emissions002.dat`, and so on. Each file has 24 rows and no header. The first value is the hour index (`0`–`23`); following values are hourly modulation factors. The generated values are `1` for every hour, so the hourly baseline remains at the full point-source rate. For a repeating daily schedule, factors can be set to `1` during operating hours and `0` outside them. The short puff schedule is controlled by `emissions_timeseries.txt`.

| Field | Structure / meaning |
| ---: | --- |
| 1 | Hour index, `0` through `23` |
| 2 onward | Hourly modulation factor values |

Example:

```text
2,1,1
```

The `001` suffix is the source number, not necessarily the source-group ID.

### `Buildings.txt` — building polygon input to the converter

This file is read by `buildings_txt_to_dat.py`; GRAL reads the converted `buildings.dat`. After its two introductory lines, each line describes one building.

| Field | Structure / meaning |
| --- | --- |
| 1 | Building name |
| 2–3 | Top and bottom height [m] |
| 4 | Polygon area [m²] |
| 5 | Number of vertices |
| 6 onward | Repeating X,Y coordinate pairs [m] for the footprint |

Example:

```text
Building_1,13,0,1505.3,5,243492.9,2691449.2,243492.9,2691494,243526.5,2691494,243526.5,2691449.2,243492.9,2691449.2
```

## Generated and GRAL output files

### `buildings.dat`

Generated from `Buildings.txt` by `buildings_txt_to_dat.py`. It rasterizes building footprints onto the GRAL grid as cell-centre coordinates and heights; GRAL uses it as building input.

### `.grz`

Compressed GRAL concentration output. `gral_to_npz.py` reads these files to assemble concentration fields for the plume visualization.

### `Vertical_Concentrations.txt`

Text output of the 3D concentration field, with values for each vertical layer and a topography grid. GRAL reports the layer concentrations as an average over the run; the numbered `.grz` files contain the time-resolved results.

## Code and configuration

### `model_inputs.json`

This is the editable configuration for each scenario. It supplies wind, date/time, interval and duration, number of sources, each source's coordinates and stack properties, base emission rate, source group, and `emissions_at_time_s` puff times. For example, `[0,20]` activates a source at t=0 s and t=20 s, for one interval each.

| JSON input | Meaning |
| --- | --- |
| `wind_speed_m_s`, `wind_direction_deg` | On-site wind conditions |
| `day`, `month`, `year`, `hour`, `minute`, `second` | Scenario start time in UAE local time |
| `interval_s`, `duration_s` | Output step and simulation duration |
| `number_of_emission_sources` | Must match the number of source objects |
| `emission_sources` | List of source definitions |
| `source_group` | Source-group ID used in GRAL time-series columns |
| `x_m`, `y_m`, `z_m`, `emission_rate_kg_h` | Source position and base rate |
| `exit_velocity_m_s`, `diameter_m`, `temperature_k` | Stack properties |
| `emissions_at_time_s` | Seconds from start when that source is active |

### Python code in usage sequence

1. `generate_metrology_and_emission.py` reads `model_inputs.json`. It calls `nearest_weather_station.py`, which looks up Open-Meteo cloud cover and shortwave radiation at the GRAL domain centre. If needed, that code calls `solar_irradiance.py`; `stability_class.py` calculates stability. The generator writes `mettimeseries.dat`, `meteopgt.all`, `point.dat`, `emissions_timeseries.txt`, one `emissions###.dat` per source, and updates source groups in `GRAL.geb`. `Pollutant.txt` and `in.dat` remain the project settings files.
2. `buildings_txt_to_dat.py` converts `Buildings.txt` into `buildings.dat` when the buildings or grid change.
3. GRAL runs from the project folder using `Run_Model.bat` and writes `.grz` results.
4. `gral_to_npz.py` reads the GRAL concentration results and writes `gral_timeseries.npz`.
5. `make_gral_plume_video.py` uses the concentration data and buildings to create `gral_plume_with_buildings.gif`.

Other helper files: `nearest_weather_station.py` performs the weather lookup; `solar_irradiance.py` estimates clear-sky irradiance when Open-Meteo radiation is unavailable; and `stability_class.py` calculates stability from the available weather values.

## Run order

From the scenario folder you want to run:

1. Edit that folder's `model_inputs.json`.
2. Generate meteorology and emissions:

   ```text
   python generate_metrology_and_emission.py
   ```

3. If buildings or the grid changed, convert the building polygons:

   ```text
   python buildings_txt_to_dat.py
   ```

4. Run GRAL, for example with `Run_Model.bat`.
5. Convert the new `.grz` results:

   ```text
   python gral_to_npz.py
   ```

6. Make the plume GIF:

   ```text
   python make_gral_plume_video.py
   ```
## Result
One source, one emission event:
![description](1_plume_1_puff/Computation/gral_plume_with_buildings.gif)

One source, multiple emission events:
![description](1_plume_2_puffs_t0_t20/Computation/gral_plume_with_buildings.gif)

Two sources, one emission event each:
![description](2_plumes_1_puff_each/Computation/gral_plume_with_buildings.gif)

Two sources, multiple emission events each:
![description](2_plumes_2_puffs_each_t0_t20/Computation/gral_plume_with_buildings.gif)
