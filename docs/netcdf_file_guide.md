# Guide to the monthly storm netCDF files

This guide uses ASD-STE100 Simplified Technical English. It gives the contents of the
files `storms_gridsat_wv_YYYY-MM.nc`. You can use this guide without the file.

## 1 Purpose of the files

Each file holds data for one month of tracked convective storms.

The file contains two types of data:

- The data from the storm tracking file (one CSV file for each year). The values do not change.
- Data from the GridSat-B1 satellite record (NOAA NCEI, version v02r01). The software
  samples the 6.7 µm water vapour channel and the 11 µm infrared (IR) channel at each storm.

The file contains upper-tropospheric humidity (UTH) for clear-sky areas (refer to 4.10).
The file also gives the 6.7 µm brightness temperature, the satellite that supplied each
value, and the view zenith angle. Use these values to calculate UTH again with different
coefficients.

## 2 File structure

| Item | Value |
|---|---|
| File name | `storms_gridsat_wv_YYYY-MM.nc`, one file for each month |
| Format | netCDF-4, compressed. Use xarray, netCDF4-python, ncdump or Panoply to read it. |
| Storms in a month | A storm track is in the month in which the track starts. All rows of that track are in the same file, also rows in the next month. |
| One record | One storm at one time (one row of the tracking CSV file). The dimension name is `obs`. |
| Size | Approximately 0.5 GB for a full month. The example file (40 storms) is 1.6 MB. |

### 2.1 Dimensions

| Dimension | Length | Values | Meaning |
|---|---|---|---|
| `obs` | number of rows | 0, 1, 2, ... | One storm at one time. |
| `centre` | 3 | `centroid`, `core`, `pt` | Centre point for the ring profiles (refer to 4.2). |
| `ring_k` | 6 | 0 to 5 | Square ring number. Ring k is k pixels from the centre pixel. |
| `shell` | 5 | `0-1`, `1-1.5`, `1.5-2`, `2-3`, `3-5` | Elliptical shell around the storm, in units of the storm ellipse (refer to 4.7). |
| `sector` | 9 | `all`, `along`, `cross`, `front`, `rear`, `front_left`, `front_right`, `rear_left`, `rear_right` | Part of a shell (refer to 4.7). |
| `dt_hours` | 25 | −24 to +48, step 3 | Time from the storm time t0, in hours. |
| `zone` | 5 | `footprint`, `0_100km`, `100_200km`, `200_400km`, `400_800km` | Fixed area for the local evolution (refer to 4.8). |

Most variables have only the `obs` dimension. Four groups have more dimensions:

| Name prefix | Dimensions | Contents |
|---|---|---|
| `prof_` | obs, centre, ring_k | Square-ring profiles |
| `shell_` | obs, shell, sector | Elliptical shells and sectors |
| `local_` | obs, dt_hours, zone | Local evolution from −24 h to +48 h at the same place |
| `control_` | obs, dt_hours, zone | The same as `local_`, but on a different day (the control) |

### 2.2 Variable attributes

Each variable has these attributes:

| Attribute | Meaning |
|---|---|
| `long_name` | Short description |
| `units` | Units (`K`, `km`, `degree`, `1` for a fraction or a count) |
| `source` | `tracking CSV` or `GridSat pipeline` |
| `source_variable` | The GridSat variable or variables that the software used (refer to the table below) |
| `pixel_selection` | Only on clear-sky 6.7 µm values. It gives the clear-sky test. |

| `source_variable` | Meaning |
|---|---|
| `irwvp` | The value comes from the GridSat 6.7 µm brightness temperature. |
| `irwin_cdr` | The value comes from the GridSat 11 µm (IR) brightness temperature, or from the footprint. The software makes the footprint from IR. |
| `irwvp, irwin_cdr` | The value uses both channels, for example 6.7 µm minus IR. |
| `irwin_cdr, irwvp` | The value uses the clear-sky test. The test uses IR and a valid 6.7 µm value. |
| `satid_wv, satname, satlon, satlat` | Satellite name or view zenith angle (refer to 4.9). |

Four variables do not come from GridSat data: `has_gridsat`, `motion_dir_deg`,
`motion_speed_ms` (from the track) and `control_shift_days`.

### 2.3 Missing values

| Data type | Missing value |
|---|---|
| Floating point | NaN |
| Integer flags made by the software | −1. For `control_shift_days`, −99. |
| Text (satellite names) | Empty text |
| Tracking CSV columns | The same value as in the CSV file |

A storm row without a GridSat footprint has missing values in most GridSat variables.

## 3 Definitions

| Term | Definition |
|---|---|
| Pixel | One GridSat grid cell, 0.07° × 0.07° (approximately 7.8 km at the equator). |
| IR | GridSat `irwin_cdr`, the 11 µm brightness temperature. |
| 6.7 µm, WV | GridSat `irwvp`, the 6.7 µm water vapour brightness temperature. |
| Cold pixel | A pixel with IR less than 245 K. |
| Clear-sky pixel | A pixel where the lowest IR in the 5 × 5 pixels around it is 260 K or more, and the 6.7 µm value is valid. |
| All-sky | All pixels with a valid 6.7 µm value, clear or cloudy. |
| Bad value | IR or 6.7 µm values less than 160 K are bad values. The software does not use them. |
| Track point | The storm position (`latitude`, `longitude`) in the tracking CSV file. |
| Footprint | The GridSat pixels that belong to the storm at that time (refer to 4.1). |
| Core | The coldest IR pixel in the footprint. |
| Centroid | The area-weighted centre of the footprint. |
| t0 | The time of the storm row. |
| Latitude range | The GridSat data in the files is from 60° S to 60° N. |
| Longitude | GridSat longitudes in the file are from 0° to 360°. |

## 4 Variable groups

Appendix A gives each variable name, dimensions, units and a short description. This
section gives the method for each group.

### 4.1 Footprint and `fp_flag`

The software finds the footprint of each storm row as follows:

1. It finds all cold pixels in the storm bounding box from the tracking file
   (`min_lat`, `max_lat`, `min_lon`, `max_lon`) plus 0.1°.
2. It gives each cold pixel to the nearest storm centre.
3. If a storm gets no pixels, it uses the coldest pixels in the bounding box. The
   number of pixels is equal to the tracked `pixel_count` multiplied by 2.04. This
   number changes the tracking pixels (0.1°) to GridSat pixels (0.07°).

`fp_flag` gives the method:

| `fp_flag` | Meaning |
|---|---|
| 0 | Standard footprint. All pixels are cold (IR less than 245 K). |
| 1 | Marginal storm. GridSat has no cold pixel in the box. The footprint is the coldest pixels in the box. Use `gs_ir_min` and `gs_ir_max` to see the temperatures. |
| 2 | No footprint. The tracking row has no bounding box, or the box has no valid IR. |
| −1 | No GridSat file for this time. |

For the strict footprint, use only rows with `fp_flag` equal to 0.

Variables: `gs_npix`, `gs_area_km2`, `gs_ir_min`, `gs_ir_max`, `centroid_lat`, `centroid_lon`, `has_gridsat`.

### 4.2 6.7 µm in the footprint

These variables use all footprint pixels with a valid 6.7 µm value (all-sky):

- `wv_min`, `wv_mean`, `wv_p10`, `wv_p50`, `wv_p90`: statistics of the 6.7 µm brightness temperature.
- `wv_valid_frac`: the fraction of footprint pixels with a valid 6.7 µm value.
- `wvmir_max`: the largest value of 6.7 µm minus IR. A positive value can show an overshooting top.
- `ot_npix`, `ot_frac`: the number and fraction of pixels where 6.7 µm is warmer than IR.

### 4.3 Pixel boxes

The software uses square boxes of 3 × 3, 5 × 5, 7 × 7, 9 × 9 and 11 × 11 pixels. An
11 × 11 box is approximately 86 km wide.

- `coreN_*`: box of N × N pixels around the core.
- `ptN_*`: box of N × N pixels around the track point.

`ptN_cold_frac` is the fraction of cold pixels in the box. `ptN_in_storm_frac` is the
fraction of the box in the footprint of this storm. `core_offset_km` is the distance from
the track point to the core.

### 4.4 Weighted means and ring profiles

For each centre (core, centroid, track point), the software calculates a weighted mean
over the 11 × 11 box:

- Weight = 1 / (d² + d0²). d is the distance from the centre pixel. d0 is 7.79 km (one pixel).
- Variables: `core_wv_wmean`, `centroid_wv_wmean`, `pt_wv_wmean` (6.7 µm), and `*_ir_wmean` (IR).

The `prof_` variables give the same data as a profile. Ring k is the square ring of
pixels at k pixels from the centre. Ring 0 is the centre pixel. Ring 5 is the edge of the
11 × 11 box.

### 4.5 Distance rings

The rings are at a fixed distance from the edge of the footprint: 0–100 km, 100–200 km,
200–400 km and 400–800 km. Each pixel outside storms belongs to the nearest storm. Thus a
ring does not include pixels that are nearer to a different storm.

- `wvbt_A_Bkm`: the median clear-sky 6.7 µm brightness temperature in the ring.
- `clear_frac_A_Bkm`: the fraction of clear-sky pixels in the ring.

### 4.6 Storm shape and motion

The software fits an ellipse to the footprint pixels. It uses the covariance of the pixel
positions in km.

| Variable | Meaning |
|---|---|
| `gs_a_km`, `gs_b_km` | Semi-major and semi-minor axes. The minimum value is 4 km. |
| `gs_aspect` | `gs_a_km` / `gs_b_km` |
| `gs_orient_deg` | Direction of the long axis, clockwise from north, 0° to 180° |
| `gs_solidity` | Footprint area / area of the convex hull. A value near 1 shows a compact storm. |
| `gs_nfrag` | Number of separate parts of the footprint |
| `gs_centroid_lat`, `gs_centroid_lon` | Centre of the ellipse (mean pixel position) |
| `core_u_over_a`, `core_v_over_b` | Position of the core in the ellipse, along and across the long axis |
| `motion_dir_deg` | Direction in which the storm moves, clockwise from north |
| `motion_speed_ms` | Storm speed in m/s, from the track positions before and after t0 |

The ellipse in the tracking CSV (`semi_major`, `semi_minor`, `inclination`) is different.
It comes from the tracking software, and its axes are in degrees.

### 4.7 Elliptical shells, sectors and quarters

The software uses the ellipse to make shells. ρ is the distance from the storm centre in
units of the ellipse (ρ = 1 on the ellipse). Shell `1-1.5` is the area where ρ is more than
1 and not more than 1.5. Shell `0-1` also includes all footprint pixels. The software does
not sample pixels more than 900 km from the storm centre.

The sectors divide each shell:

| Sector | Pixels |
|---|---|
| `all` | All pixels in the shell |
| `along` | Within 45° of the ellipse long axis |
| `cross` | More than 45° from the ellipse long axis |
| `front`, `rear` | In front of or behind the storm, relative to the direction of motion |
| `front_left`, `front_right`, `rear_left`, `rear_right` | The four quarters, relative to the direction of motion |

If the storm motion is not known, the software samples only `all`, `along` and `cross`.

`shell_q_usable` is 1 for a usable quarter and 0 for a quarter that is not usable. A
quarter is usable if all of these conditions are true:

- The quarter has 10 or more clear-sky pixels.
- Other storms cover 10% of the quarter or less.
- The storm speed is from 5 m/s to 20 m/s.

For each shell, the file also gives:

- `nq_<shell>`: the number of usable quarters, 0 to 4.
- `qmask_<shell>`: the usable quarters as a bit mask. 1 = front_left, 2 = front_right,
  4 = rear_left, 8 = rear_right. For example, 5 = front_left and rear_left.

The `ell_` and `circ_` variables give one value for the area out to 5 storm radii:

- `ell_`: the area where ρ is 5 or less. Weight = 1 / (ρ² + 0.25).
- `circ_`: a circle with a radius of 5 × √(a × b). The weight uses the same formula with
  the distance divided by √(a × b).
- `_wmean` is the weighted mean. `_mean` and `_median` do not use weights.

### 4.8 Local evolution (`local_`) and control (`control_`)

The local evolution shows how the 6.7 µm field changes at a fixed place around the storm.

1. At t0, the software makes five zones: the footprint and the four distance rings
   (refer to 4.5). For the rings, it uses every second pixel in each direction.
2. The zones do not move. The local rings use the distance from this storm only. Thus
   they can include pixels that are nearer to a different storm (this is different
   from 4.5). Use `other_frac` to find these pixels.
3. The software samples the zones at each GridSat time from t0 − 24 h to t0 + 48 h.

The control uses the same zones at the same time of day on a different day. The day is
3 or 4 days before t0, or 3, 4 or 5 days after t0. `control_shift_days` gives the shift.
The control shows the usual change at that place without this storm.

| Variable (after the prefix) | Meaning |
|---|---|
| `wv_clear` | Median clear-sky 6.7 µm brightness temperature |
| `wv_allsky` | Median all-sky 6.7 µm brightness temperature |
| `clear_frac` | Fraction of clear-sky pixels |
| `cold_frac` | Fraction of cold pixels |
| `self_frac` | Fraction of pixels in the footprint of this storm at that time |
| `other_frac` | Fraction of pixels in the footprint of a different storm |

Before you compare `local_` with `control_`, examine `other_frac`. Other storms can be
in the zone at the storm time or at the control time.

### 4.9 Satellite and view angle

Each 6.7 µm value has three more variables. They have the same name with a different
ending:

| Ending | Meaning |
|---|---|
| `wv_platform` | Name of the satellite that supplied most of the pixels, for example `GOES-8`, `GMS-5`, `Meteosat-5`. GridSat uses the satellite nearest to nadir. |
| `wv_platform_frac` | Fraction of the pixels from that satellite |
| `vza` | Median view zenith angle of the pixels, in degrees. The software calculates each angle from the satellite that supplied the pixel. |

For clear-sky values, these variables use only the clear-sky pixels.

The names are as follows:

- Footprint: `wv_platform`, `wv_platform_frac`, `wv_vza`.
- Centres: `core_wv_platform`, `core_vza`, and the same for `centroid_` and `pt_`.
- Rings: `wv_platform_A_Bkm`, `wv_platform_frac_A_Bkm`, `vza_A_Bkm`.
- Other groups: `ell_`, `circ_`, `shell_`, `local_` and `control_` with `wv_platform`,
  `wv_platform_frac` and `vza`.

An empty satellite name shows that there is no 6.7 µm data. Some satellites did not have
a 6.7 µm channel, for example GMS-4 and GOES-7. Thus some areas have no 6.7 µm data in
some years.

If a satellite name ends with "(nearest)", the GridSat input file did not have
`satid_wv`. In this condition, the software used the nearest satellite. This name can be
incorrect. If the software used each satellite's own coefficients, it did not calculate
UTH for these values.

### 4.10 Upper-tropospheric humidity (UTH)

The software calculates UTH for each clear-sky pixel before it calculates statistics:

UTH (%) = exp(a + b × BT)

BT is the 6.7 µm brightness temperature of the pixel (GridSat `irwvp`). The values of a
and b change with the view zenith angle of the pixel. The method is the FIDUCEO method
(Lang et al. 2020). UTH is the mean relative humidity, over liquid water, in a layer of
the upper troposphere. The global attribute `uth_method` gives the coefficient table and
the satellite used.

By default, the software uses the coefficients of the HIRS channel 12 on NOAA-14 for all
satellites. GridSat calibrates `irwvp` to HIRS channel 12. Refer to
`uth_coef/METHOD.md` for the method and the tests.

| Variable | Meaning |
|---|---|
| `uth_A_Bkm` | Median clear-sky UTH in the distance ring (refer to 4.5) |
| `ell_uth_clear_wmean`, `circ_uth_clear_wmean` | Weighted mean of clear-sky UTH (refer to 4.7) |
| `ell_uth_clear_mean`, `circ_uth_clear_mean` | Mean of clear-sky UTH without weights |
| `ell_uth_clear_median`, `circ_uth_clear_median` | Median of clear-sky UTH |
| `shell_uth_clear` | Median clear-sky UTH in each shell and sector |
| `local_uth_clear`, `control_uth_clear` | Median clear-sky UTH in each zone and at each time (refer to 4.8) |

Each UTH variable uses the same pixels as the clear-sky BT variable with the same name
(for example `wvbt_0_100km` and `uth_0_100km`).

Notes:

- The software does not calculate UTH in cloud. In cloud, the 6.7 µm BT is the
  temperature of the cloud top. Thus the footprint and the pixel boxes have no UTH.
- UTH can be more than 100 % near storms. Thin cirrus can pass the clear-sky test and
  make the BT colder. The software keeps values to 200 %. A value more than 200 % is
  cloud or a bad pixel. The software sets these values to missing.
- The accuracy of one UTH value is approximately 7 %RH (approximately 18 %). The
  accuracy is better in the tropics (approximately 5 %RH). Refer to `uth_coef/METHOD.md`.

### 4.11 Data from the tracking CSV file

The file contains all columns of the tracking CSV file, without changes. Each column has
the attribute `source = "tracking CSV"`. The names are:

`frame`, `feature`, `datetime`, `latitude`, `longitude`, `cell`, `time_cell`, `year`,
`month`, `day`, `time`, `pixel_count`, `pixels_below_220`, `pixels_below_200`,
`convective_fraction`, `minTB_feature`, `minTB_cell`, `avgTB_feature`, `avgTB_cell`,
`maxTB_feature`, `maxTB_cell`, `10th`, `25th`, `50th`, `75th`, `90th`, `95th`, `99th`,
`std_dev_tb`, `radius`, `max_radius_cell`, `total_hours`, `lifetime_hours`,
`lifetime_num_cs`, `avg_optical_thickness`, `max_optical_thickness`, `squared_corr`,
`wind_speed`, `wind_dir`, `wind_dir_letter`, `min_lat`, `max_lat`, `min_lon`, `max_lon`,
`land_water_mask`, `percent_overlap`, `percent_non_overlap`, `cs_gradient`,
`central_latitude`, `central_longitude`, `semi_major`, `semi_minor`, `inclination`,
`eccentricity`.

Refer to the documentation of the tracking data for the meaning of these columns.

Notes:

- `datetime` is the storm time as a netCDF time variable. The CSV column `time` is also
  in the file. It is text.
- Each storm has one `cell` number. Use `cell` to find all rows of one storm.

## 5 Global attributes

| Attribute | Meaning |
|---|---|
| `title` | Title of the file |
| `month` | The month of the file (YYYY-MM) |
| `n_obs` | Number of rows |
| `storm_source` | The monthly storm CSV file that the software used |
| `gridsat` | The GridSat version and channels |
| `footprint_threshold_K` | 245 K |
| `clear_sky_threshold_K` | 260 K |
| `humidity_note` | How the file gives humidity: clear-sky UTH, and the BT, satellite and view angle |
| `uth_method` | The UTH formula, the coefficient table and the satellite used for the coefficients |
| `conventions_note` | The rules for missing values |
| `created` | Date and time when the software made the file |

## 6 How to read the file

Python example:

```python
import xarray as xr

ds = xr.open_dataset("storms_gridsat_wv_1995-09.nc")

# Use only standard footprints
good = ds.where(ds.fp_flag == 0, drop=True)

# All rows of one storm
one = ds.where(ds.cell == 707077, drop=True)

# Local evolution of clear-sky 6.7 um in the 0-100 km ring, minus the control
diff = ds.local_wv_clear.sel(zone="0_100km") - ds.control_wv_clear.sel(zone="0_100km")

# Clear-sky UTH (%) near the storm, and its change from the control
duth = ds.local_uth_clear.sel(zone="0_100km") - ds.control_uth_clear.sel(zone="0_100km")

# Satellite names are bytes; change them to text
names = ds.wv_platform.astype(str)
```

## Appendix A Variables made by the software

The table does not include the tracking CSV columns (refer to 4.11). The descriptions
are the `long_name` attributes in the file. Make this table again with
`python3 docs/make_variable_table.py <file>`.

| Variable | Dimensions | Type | Units | GridSat source | Description |
|---|---|---|---|---|---|
| `gs_npix` | obs | int32 | 1 | irwin_cdr | number of GridSat pixels in the storm footprint |
| `gs_area_km2` | obs | float32 | km2 | irwin_cdr | area of the storm footprint |
| `fp_flag` | obs | int8 | 1 | irwin_cdr | how the GridSat footprint was found |
| `gs_ir_min` | obs | float32 | K | irwin_cdr | coldest 11 um (IR) brightness temperature in the footprint |
| `gs_ir_max` | obs | float32 | K | irwin_cdr | warmest 11 um (IR) brightness temperature in the footprint |
| `wv_valid_frac` | obs | float32 | 1 | irwvp | fraction of footprint pixels with a valid 6.7 um value |
| `wv_platform` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied most valid 6.7 um pixels in the footprint |
| `wv_platform_frac` | obs | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the footprint 6.7 um pixels from wv_platform |
| `wv_vza` | obs | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the footprint 6.7 um pixels, each from its own platform |
| `wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the footprint (all sky):  |
| `wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the footprint (all sky):  |
| `wv_p10` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the footprint (all sky):  |
| `wv_p50` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the footprint (all sky):  |
| `wv_p90` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the footprint (all sky):  |
| `wvmir_max` | obs | float32 | K | irwvp, irwin_cdr | largest (6.7 um minus 11 um) brightness temperature difference in the footprint |
| `ot_npix` | obs | int32 | 1 | irwvp, irwin_cdr | number of footprint pixels where 6.7 um is warmer than 11 um (overshooting-top signal) |
| `ot_frac` | obs | float32 | 1 | irwvp, irwin_cdr | fraction of valid footprint pixels where 6.7 um is warmer than 11 um |
| `centroid_lat` | obs | float32 | degrees_north | irwin_cdr | area-weighted centre of the footprint (on the sphere) |
| `centroid_lon` | obs | float32 | degrees_east | irwin_cdr | area-weighted centre of the footprint (on the sphere), 0-360 |
| `core_wv_wmean` | obs | float32 | K | irwvp | 6.7 um brightness temperature, 1/(d^2+d0^2) weighted mean over the 11x11 box about the  |
| `core_ir_wmean` | obs | float32 | K | irwin_cdr | 11 um brightness temperature, 1/(d^2+d0^2) weighted mean over the 11x11 box about the  |
| `core_wv_platform` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied the 6.7 um value of the  pixel |
| `core_vza` | obs | float32 | degree | satid_wv, satname, satlon, satlat | view zenith angle of the  pixel from its 6.7 um platform |
| `centroid_wv_wmean` | obs | float32 | K | irwvp | 6.7 um brightness temperature, 1/(d^2+d0^2) weighted mean over the 11x11 box about the  |
| `centroid_ir_wmean` | obs | float32 | K | irwin_cdr | 11 um brightness temperature, 1/(d^2+d0^2) weighted mean over the 11x11 box about the  |
| `centroid_wv_platform` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied the 6.7 um value of the  pixel |
| `centroid_vza` | obs | float32 | degree | satid_wv, satname, satlon, satlat | view zenith angle of the  pixel from its 6.7 um platform |
| `pt_wv_wmean` | obs | float32 | K | irwvp | 6.7 um brightness temperature, 1/(d^2+d0^2) weighted mean over the 11x11 box about the  |
| `pt_ir_wmean` | obs | float32 | K | irwin_cdr | 11 um brightness temperature, 1/(d^2+d0^2) weighted mean over the 11x11 box about the  |
| `pt_wv_platform` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied the 6.7 um value of the  pixel |
| `pt_vza` | obs | float32 | degree | satid_wv, satname, satlon, satlat | view zenith angle of the  pixel from its 6.7 um platform |
| `core_lat` | obs | float32 | degrees_north | irwin_cdr | latitude of the coldest footprint pixel (core) |
| `core_lon` | obs | float32 | degrees_east | irwin_cdr | longitude of the coldest footprint pixel (core), 0-360 |
| `core_offset_km` | obs | float32 | km | irwin_cdr | distance from the track point to the core |
| `core3_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 3x3 pixel box about the core: mean |
| `core3_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 3x3 pixel box about the core: min |
| `core3_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 3x3 pixel box about the core: std |
| `core3_ir_mean` | obs | float32 | K | irwin_cdr | mean 11 um brightness temperature in the 3x3 pixel box about the core |
| `core5_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 5x5 pixel box about the core: mean |
| `core5_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 5x5 pixel box about the core: min |
| `core5_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 5x5 pixel box about the core: std |
| `core5_ir_mean` | obs | float32 | K | irwin_cdr | mean 11 um brightness temperature in the 5x5 pixel box about the core |
| `core7_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 7x7 pixel box about the core: mean |
| `core7_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 7x7 pixel box about the core: min |
| `core7_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 7x7 pixel box about the core: std |
| `core7_ir_mean` | obs | float32 | K | irwin_cdr | mean 11 um brightness temperature in the 7x7 pixel box about the core |
| `core9_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 9x9 pixel box about the core: mean |
| `core9_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 9x9 pixel box about the core: min |
| `core9_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 9x9 pixel box about the core: std |
| `core9_ir_mean` | obs | float32 | K | irwin_cdr | mean 11 um brightness temperature in the 9x9 pixel box about the core |
| `core11_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 11x11 pixel box about the core: mean |
| `core11_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 11x11 pixel box about the core: min |
| `core11_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 11x11 pixel box about the core: std |
| `core11_ir_mean` | obs | float32 | K | irwin_cdr | mean 11 um brightness temperature in the 11x11 pixel box about the core |
| `pt3_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 3x3 pixel box about the track point: mean |
| `pt3_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 3x3 pixel box about the track point: min |
| `pt3_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 3x3 pixel box about the track point: std |
| `pt3_ir_min` | obs | float32 | K | irwin_cdr | coldest 11 um brightness temperature in the 3x3 pixel box about the track point |
| `pt3_cold_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 3x3 box about the track point with 11 um < 245 K |
| `pt3_in_storm_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 3x3 box about the track point inside this storm's footprint |
| `pt5_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 5x5 pixel box about the track point: mean |
| `pt5_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 5x5 pixel box about the track point: min |
| `pt5_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 5x5 pixel box about the track point: std |
| `pt5_ir_min` | obs | float32 | K | irwin_cdr | coldest 11 um brightness temperature in the 5x5 pixel box about the track point |
| `pt5_cold_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 5x5 box about the track point with 11 um < 245 K |
| `pt5_in_storm_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 5x5 box about the track point inside this storm's footprint |
| `pt7_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 7x7 pixel box about the track point: mean |
| `pt7_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 7x7 pixel box about the track point: min |
| `pt7_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 7x7 pixel box about the track point: std |
| `pt7_ir_min` | obs | float32 | K | irwin_cdr | coldest 11 um brightness temperature in the 7x7 pixel box about the track point |
| `pt7_cold_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 7x7 box about the track point with 11 um < 245 K |
| `pt7_in_storm_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 7x7 box about the track point inside this storm's footprint |
| `pt9_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 9x9 pixel box about the track point: mean |
| `pt9_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 9x9 pixel box about the track point: min |
| `pt9_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 9x9 pixel box about the track point: std |
| `pt9_ir_min` | obs | float32 | K | irwin_cdr | coldest 11 um brightness temperature in the 9x9 pixel box about the track point |
| `pt9_cold_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 9x9 box about the track point with 11 um < 245 K |
| `pt9_in_storm_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 9x9 box about the track point inside this storm's footprint |
| `pt11_wv_mean` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 11x11 pixel box about the track point: mean |
| `pt11_wv_min` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 11x11 pixel box about the track point: min |
| `pt11_wv_std` | obs | float32 | K | irwvp | 6.7 um brightness temperature in the 11x11 pixel box about the track point: std |
| `pt11_ir_min` | obs | float32 | K | irwin_cdr | coldest 11 um brightness temperature in the 11x11 pixel box about the track point |
| `pt11_cold_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 11x11 box about the track point with 11 um < 245 K |
| `pt11_in_storm_frac` | obs | float32 | 1 | irwin_cdr | fraction of the 11x11 box about the track point inside this storm's footprint |
| `wvbt_0_100km` | obs | float32 | K | irwvp | median clear-sky 6.7 um brightness temperature, 0-100 km from the footprint edge |
| `uth_0_100km` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | median clear-sky UTH, 0-100 km from the footprint edge |
| `clear_frac_0_100km` | obs | float32 | 1 | irwin_cdr, irwvp | clear-sky fraction, 0-100 km from the footprint edge |
| `wv_platform_0_100km` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied most clear-sky 6.7 um pixels, 0-100 km from the footprint edge |
| `wv_platform_frac_0_100km` | obs | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the clear-sky 6.7 um pixels, 0-100 km from the edge, from wv_platform_0_100km |
| `vza_0_100km` | obs | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the clear-sky 6.7 um pixels, 0-100 km from the footprint edge |
| `wvbt_100_200km` | obs | float32 | K | irwvp | median clear-sky 6.7 um brightness temperature, 100-200 km from the footprint edge |
| `uth_100_200km` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | median clear-sky UTH, 100-200 km from the footprint edge |
| `clear_frac_100_200km` | obs | float32 | 1 | irwin_cdr, irwvp | clear-sky fraction, 100-200 km from the footprint edge |
| `wv_platform_100_200km` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied most clear-sky 6.7 um pixels, 100-200 km from the footprint edge |
| `wv_platform_frac_100_200km` | obs | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the clear-sky 6.7 um pixels, 100-200 km from the edge, from wv_platform_100_200km |
| `vza_100_200km` | obs | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the clear-sky 6.7 um pixels, 100-200 km from the footprint edge |
| `wvbt_200_400km` | obs | float32 | K | irwvp | median clear-sky 6.7 um brightness temperature, 200-400 km from the footprint edge |
| `uth_200_400km` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | median clear-sky UTH, 200-400 km from the footprint edge |
| `clear_frac_200_400km` | obs | float32 | 1 | irwin_cdr, irwvp | clear-sky fraction, 200-400 km from the footprint edge |
| `wv_platform_200_400km` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied most clear-sky 6.7 um pixels, 200-400 km from the footprint edge |
| `wv_platform_frac_200_400km` | obs | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the clear-sky 6.7 um pixels, 200-400 km from the edge, from wv_platform_200_400km |
| `vza_200_400km` | obs | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the clear-sky 6.7 um pixels, 200-400 km from the footprint edge |
| `wvbt_400_800km` | obs | float32 | K | irwvp | median clear-sky 6.7 um brightness temperature, 400-800 km from the footprint edge |
| `uth_400_800km` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | median clear-sky UTH, 400-800 km from the footprint edge |
| `clear_frac_400_800km` | obs | float32 | 1 | irwin_cdr, irwvp | clear-sky fraction, 400-800 km from the footprint edge |
| `wv_platform_400_800km` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied most clear-sky 6.7 um pixels, 400-800 km from the footprint edge |
| `wv_platform_frac_400_800km` | obs | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the clear-sky 6.7 um pixels, 400-800 km from the edge, from wv_platform_400_800km |
| `vza_400_800km` | obs | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the clear-sky 6.7 um pixels, 400-800 km from the footprint edge |
| `has_gridsat` | obs | float32 | 1 |  | 1 if a GridSat file exists for this time, else 0 |
| `gs_centroid_lat` | obs | float32 | degrees_north | irwin_cdr | mean latitude of the footprint pixels (centre of the fitted ellipse) |
| `gs_centroid_lon` | obs | float32 | degrees_east | irwin_cdr | mean longitude of the footprint pixels (centre of the fitted ellipse), 0-360 |
| `gs_a_km` | obs | float32 | km | irwin_cdr | semi-major axis of the ellipse fitted to the footprint |
| `gs_b_km` | obs | float32 | km | irwin_cdr | semi-minor axis of the ellipse fitted to the footprint |
| `gs_aspect` | obs | float32 | 1 | irwin_cdr | gs_a_km / gs_b_km |
| `gs_orient_deg` | obs | float32 | degree | irwin_cdr | direction of the ellipse long axis, clockwise from north (0-180) |
| `gs_solidity` | obs | float32 | 1 | irwin_cdr | footprint area / area of its convex hull |
| `gs_nfrag` | obs | int32 | 1 | irwin_cdr | number of separate (8-connected) parts of the footprint |
| `core_u_over_a` | obs | float32 | 1 | irwin_cdr | core position along the ellipse long axis, in units of gs_a_km |
| `core_v_over_b` | obs | float32 | 1 | irwin_cdr | core position across the ellipse long axis, in units of gs_b_km |
| `motion_dir_deg` | obs | float32 | degree |  | direction of storm motion, clockwise from north (towards) |
| `motion_speed_ms` | obs | float32 | m s-1 |  | storm motion speed from the track (centred difference) |
| `ell_wv_clear_wmean` | obs | float32 | K | irwvp | clear-sky 6.7 um brightness temperature, ell weighted mean out to 5 storm radii |
| `ell_wv_clear_mean` | obs | float32 | K | irwvp | clear-sky 6.7 um brightness temperature, ell plain mean out to 5 storm radii |
| `ell_wv_clear_median` | obs | float32 | K | irwvp | clear-sky 6.7 um brightness temperature, ell median out to 5 storm radii |
| `ell_uth_clear_wmean` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | clear-sky UTH, ell weighted mean out to 5 storm radii |
| `ell_uth_clear_mean` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | clear-sky UTH, ell plain mean out to 5 storm radii |
| `ell_uth_clear_median` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | clear-sky UTH, ell median out to 5 storm radii |
| `ell_wv_all_wmean` | obs | float32 | K | irwvp | all-sky 6.7 um brightness temperature, ell weighted mean out to 5 storm radii |
| `ell_wv_all_mean` | obs | float32 | K | irwvp | all-sky 6.7 um brightness temperature, ell plain mean out to 5 storm radii |
| `ell_clear_frac` | obs | float32 | 1 | irwin_cdr, irwvp | clear-sky fraction, ell region out to 5 storm radii |
| `ell_clear_wfrac` | obs | float32 | 1 | irwin_cdr, irwvp | clear-sky fraction, ell weighted, out to 5 storm radii |
| `ell_wv_platform` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied most ell clear-sky 6.7 um pixels |
| `ell_wv_platform_frac` | obs | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the ell clear-sky 6.7 um pixels from ell_wv_platform |
| `ell_vza` | obs | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the ell clear-sky 6.7 um pixels |
| `circ_wv_clear_wmean` | obs | float32 | K | irwvp | clear-sky 6.7 um brightness temperature, circ weighted mean out to 5 storm radii |
| `circ_wv_clear_mean` | obs | float32 | K | irwvp | clear-sky 6.7 um brightness temperature, circ plain mean out to 5 storm radii |
| `circ_wv_clear_median` | obs | float32 | K | irwvp | clear-sky 6.7 um brightness temperature, circ median out to 5 storm radii |
| `circ_uth_clear_wmean` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | clear-sky UTH, circ weighted mean out to 5 storm radii |
| `circ_uth_clear_mean` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | clear-sky UTH, circ plain mean out to 5 storm radii |
| `circ_uth_clear_median` | obs | float32 | % | irwvp, satid_wv, satname, satlon, satlat | clear-sky UTH, circ median out to 5 storm radii |
| `circ_wv_all_wmean` | obs | float32 | K | irwvp | all-sky 6.7 um brightness temperature, circ weighted mean out to 5 storm radii |
| `circ_wv_all_mean` | obs | float32 | K | irwvp | all-sky 6.7 um brightness temperature, circ plain mean out to 5 storm radii |
| `circ_clear_frac` | obs | float32 | 1 | irwin_cdr, irwvp | clear-sky fraction, circ region out to 5 storm radii |
| `circ_clear_wfrac` | obs | float32 | 1 | irwin_cdr, irwvp | clear-sky fraction, circ weighted, out to 5 storm radii |
| `circ_wv_platform` | obs | |S20 |  | satid_wv, satname, satlon, satlat | platform that supplied most circ clear-sky 6.7 um pixels |
| `circ_wv_platform_frac` | obs | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the circ clear-sky 6.7 um pixels from circ_wv_platform |
| `circ_vza` | obs | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the circ clear-sky 6.7 um pixels |
| `nq_0-1` | obs | int8 | 1 | irwin_cdr, irwvp | number of usable motion quarters (0-4) in shell 0-1; -1 = not sampled |
| `nq_1-1.5` | obs | int8 | 1 | irwin_cdr, irwvp | number of usable motion quarters (0-4) in shell 1-1.5; -1 = not sampled |
| `nq_1.5-2` | obs | int8 | 1 | irwin_cdr, irwvp | number of usable motion quarters (0-4) in shell 1.5-2; -1 = not sampled |
| `nq_2-3` | obs | int8 | 1 | irwin_cdr, irwvp | number of usable motion quarters (0-4) in shell 2-3; -1 = not sampled |
| `nq_3-5` | obs | int8 | 1 | irwin_cdr, irwvp | number of usable motion quarters (0-4) in shell 3-5; -1 = not sampled |
| `qmask_0-1` | obs | int8 | 1 | irwin_cdr, irwvp | usable quarters in shell 0-1 as bits: 1 front_left, 2 front_right, 4 rear_left, 8 rear_right; -1 = not sampled |
| `qmask_1-1.5` | obs | int8 | 1 | irwin_cdr, irwvp | usable quarters in shell 1-1.5 as bits: 1 front_left, 2 front_right, 4 rear_left, 8 rear_right; -1 = not sampled |
| `qmask_1.5-2` | obs | int8 | 1 | irwin_cdr, irwvp | usable quarters in shell 1.5-2 as bits: 1 front_left, 2 front_right, 4 rear_left, 8 rear_right; -1 = not sampled |
| `qmask_2-3` | obs | int8 | 1 | irwin_cdr, irwvp | usable quarters in shell 2-3 as bits: 1 front_left, 2 front_right, 4 rear_left, 8 rear_right; -1 = not sampled |
| `qmask_3-5` | obs | int8 | 1 | irwin_cdr, irwvp | usable quarters in shell 3-5 as bits: 1 front_left, 2 front_right, 4 rear_left, 8 rear_right; -1 = not sampled |
| `prof_n` | obs, centre, ring_k | float32 | 1 | irwvp | number of valid 6.7 um pixels in the square ring |
| `prof_wv_mean` | obs, centre, ring_k | float32 | K | irwvp | mean 6.7 um brightness temperature (all sky) |
| `prof_wv_std` | obs, centre, ring_k | float32 | K | irwvp | standard deviation of 6.7 um brightness temperature (all sky) |
| `prof_ir_mean` | obs, centre, ring_k | float32 | K | irwin_cdr | mean 11 um brightness temperature |
| `shell_npix` | obs, shell, sector | float32 | 1 | irwin_cdr | number of GridSat pixels in the zone |
| `shell_n_clear` | obs, shell, sector | float32 | 1 | irwin_cdr, irwvp | number of clear-sky pixels with valid 6.7 um in the zone |
| `shell_wv_clear` | obs, shell, sector | float32 | K | irwvp | median clear-sky 6.7 um brightness temperature in the zone |
| `shell_uth_clear` | obs, shell, sector | float32 | % | irwvp, satid_wv, satname, satlon, satlat | median clear-sky UTH in the zone |
| `shell_wv_platform` | obs, shell, sector | |S24 |  | satid_wv, satname, satlon, satlat | platform that supplied most clear-sky 6.7 um pixels in the zone |
| `shell_wv_platform_frac` | obs, shell, sector | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the clear-sky 6.7 um pixels from wv_platform |
| `shell_vza` | obs, shell, sector | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the clear-sky 6.7 um pixels, each from its own platform |
| `shell_wv_allsky` | obs, shell, sector | float32 | K | irwvp | median all-sky 6.7 um brightness temperature in the zone |
| `shell_clear_frac` | obs, shell, sector | float32 | 1 | irwin_cdr, irwvp | fraction of zone pixels that are clear sky |
| `shell_cold_frac` | obs, shell, sector | float32 | 1 | irwin_cdr | fraction of zone pixels with 11 um < 245 K |
| `shell_other_frac` | obs, shell, sector | float32 | 1 | irwin_cdr | fraction of zone pixels inside other storms' footprints |
| `shell_q_usable` | obs, shell, sector | float32 | 1 | irwin_cdr, irwvp | 1 = usable quarter, 0 = not usable, missing = sector is not a quarter |
| `local_wv_clear` | obs, dt_hours, zone | float32 | K | irwvp | median clear-sky 6.7 um brightness temperature in the zone |
| `local_uth_clear` | obs, dt_hours, zone | float32 | % | irwvp, satid_wv, satname, satlon, satlat | median clear-sky UTH in the zone |
| `local_wv_platform` | obs, dt_hours, zone | |S24 |  | satid_wv, satname, satlon, satlat | platform that supplied most clear-sky 6.7 um pixels in the zone |
| `local_wv_platform_frac` | obs, dt_hours, zone | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the clear-sky 6.7 um pixels from wv_platform |
| `local_vza` | obs, dt_hours, zone | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the clear-sky 6.7 um pixels, each from its own platform |
| `local_wv_allsky` | obs, dt_hours, zone | float32 | K | irwvp | median all-sky 6.7 um brightness temperature in the zone |
| `local_clear_frac` | obs, dt_hours, zone | float32 | 1 | irwin_cdr, irwvp | fraction of zone pixels that are clear sky |
| `local_cold_frac` | obs, dt_hours, zone | float32 | 1 | irwin_cdr | fraction of zone pixels with 11 um < 245 K |
| `local_self_frac` | obs, dt_hours, zone | float32 | 1 | irwin_cdr | fraction of zone pixels inside this storm's footprint at that time |
| `local_other_frac` | obs, dt_hours, zone | float32 | 1 | irwin_cdr | fraction of zone pixels inside other storms' footprints |
| `control_shift_days` | obs | int8 | day |  | control day minus storm day (control sampled at the same clock time) |
| `control_wv_clear` | obs, dt_hours, zone | float32 | K | irwvp | median clear-sky 6.7 um brightness temperature in the zone |
| `control_uth_clear` | obs, dt_hours, zone | float32 | % | irwvp, satid_wv, satname, satlon, satlat | median clear-sky UTH in the zone |
| `control_wv_platform_frac` | obs, dt_hours, zone | float32 | 1 | satid_wv, satname, satlon, satlat | fraction of the clear-sky 6.7 um pixels from wv_platform |
| `control_vza` | obs, dt_hours, zone | float32 | degree | satid_wv, satname, satlon, satlat | median view zenith angle of the clear-sky 6.7 um pixels, each from its own platform |
| `control_wv_allsky` | obs, dt_hours, zone | float32 | K | irwvp | median all-sky 6.7 um brightness temperature in the zone |
| `control_clear_frac` | obs, dt_hours, zone | float32 | 1 | irwin_cdr, irwvp | fraction of zone pixels that are clear sky |
| `control_cold_frac` | obs, dt_hours, zone | float32 | 1 | irwin_cdr | fraction of zone pixels with 11 um < 245 K |
| `control_self_frac` | obs, dt_hours, zone | float32 | 1 | irwin_cdr | fraction of zone pixels inside this storm's footprint at that time |
| `control_other_frac` | obs, dt_hours, zone | float32 | 1 | irwin_cdr | fraction of zone pixels inside other storms' footprints |
| `control_wv_platform` | obs, dt_hours, zone | |S24 |  | satid_wv, satname, satlon, satlat | platform that supplied most clear-sky 6.7 um pixels in the zone |
