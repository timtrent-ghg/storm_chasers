# storm_chasers

Maps GridSat-B1 6.7 um water-vapour brightness temperatures onto convective storms
from tobac tracking CSVs (one file per year), for work on atmospheric water residence
time: along-track footprint, box, ring and elliptical-shell sampling, and the local
6.7 um evolution from -24 h to +48 h at every storm point, with a same-place control.


Needs Python 3.9+ with numpy, pandas, scipy, xarray, netCDF4.

One year (example 1995):

1. Download and subset GridSat (overnight; rerun the same command until no files fail):

       python3 get_gridsat.py --start "1994-12-31 00:00" --end "1996-01-02 21:00" --out gridsat_1995

2. Test the whole chain quickly on 30 storms of one month:

       python3 run_year.py --year 1995 --storms 1995.csv --gridsat gridsat_1995 --work work_1995_test --months 9 --test-cells 30

3. Run the year (resumable: rerun the same command after a stop or crash):

       python3 run_year.py --year 1995 --storms 1995.csv --gridsat gridsat_1995 --work work_1995

Outputs: work_1995/monthly/storms_gridsat_wv_1995-MM.nc (one per month, original CSV
columns + all GridSat results), work_1995/qc_1995.csv (checks), work_1995/logs/.

Scripts: get_gridsat.py (download), run_year.py (driver), storm_wv_pipeline.py (along-track),
storm_wv_shape.py (shape, shells, quarters, flags), storm_wv_local.py (-24/+48 h evolution),
storm_wv_control.py (same place, other day), build_monthly_nc.py (monthly netCDF).

Clear-sky UTH is computed per pixel (`wv_uth.py`, FIDUCEO method) and summarised with the
same statistics as the clear-sky 6.7 um BT: `uth_<ring>`, `ell_/circ_uth_clear_*`,
`shell_uth_clear`, `local_uth_clear`, `control_uth_clear`. Coefficients come from
`uth_coef/` (RTTOV 13.1, 57 sensors, view angles 0-70 deg; see `uth_coef/METHOD.md`).
By default the NOAA-14 HIRS channel-12 coefficients are used for every satellite,
because GridSat irwvp is intercalibrated towards HIRS. `run_year.py` options:

    --uth-coefs uth_coef/uth_coefficients_lat30.csv   # tropical training (default: lat60)
    --uth-method own_layer                             # default hirs_layer
    --uth-reference native                             # each satellite's own channel

Every 6.7 um sample also carries what is needed to recompute UTH offline:

- `*wv*` / `wvbt_*`: 6.7 um brightness temperatures (K), clear-sky where named so.
- `*wv_platform`: the GridSat satellite that supplied those 6.7 um pixels (from the
  packed `satid_wv`, primary = nadir-most satellite), e.g. GOES-8, GMS-5, Meteosat-5.
  Empty when no 6.7 um data. A name ending " (nearest)" means the GridSat file had no
  `satid_wv` and the platform was guessed from the nearest sub-satellite longitude;
  files from the current get_gridsat.py always include `satid_wv`.
- `*wv_platform_frac`: fraction of the pixels that came from that platform.
- `*vza` / `vza_*`: median view zenith angle (degrees) of those pixels, each from its
  own platform, using the file's sub-satellite lat/lon.

These exist for the footprint (`wv_platform`, `wv_vza`), the core/centroid/pt
centres, the fixed rings (`*_0_100km` ...), the ellipse and circle summaries
(`ell_*`, `circ_*`), every shell x sector (`shell_*`), the local evolution
(`local_*`) and the control file.


## First analysis: drying times

    python3 analysis/drying_times.py work_1995/monthly/storms_gridsat_wv_1995-0[1-5].nc --out results_1995_jan-may

Storm-minus-control composite of the local clear-sky 6.7 um evolution for each zone,
exponential fit after the moistening peak (e-folding drying time), bootstrap over
storms, and the same fit for groups (ocean/land, size, depth, month, satellite).
Writes checks.csv, curves.csv, zone_fits.csv, group_fits.csv and fig_drying_times.png.
Add `--quantity uth` for the same analysis in clear-sky UTH (%RH); outputs end in `_uth`.
Defaults: fp_flag == 0, |lat| <= 30 (`--lat-max`), storm and control from the same satellite,
view zenith angle <= 65 deg for both (`--vza-max`, negative to turn off).

## One storm's story

    python3 figures/storm_story.py work_1995/monthly/storms_gridsat_wv_1995-09.nc --cell 702974 \
        --gridsat /path/to/gridsat_1995 --out story_702974.png

One figure for one storm (cell id): maps of clear-sky UTH at birth, peak, last sighting
and afterwards (needs `--gridsat`); its cold-cloud area through life; UTH at the place it
peaked against the control; and storm minus control for every zone. `--anchor birth|death`
changes the reference time, `--quantity bt` uses the 6.7 um BT. Without `--gridsat` only
the lower panels are drawn (they come from the monthly files). Pass two months' files for
a storm that crosses a month boundary. Example: `figures/output/story_702974.png`.

## Output file guide

`docs/netcdf_file_guide.md` describes every variable in the monthly netCDF files
(written in ASD-STE100 Simplified Technical English, for readers without the code).
`test_outputs/sep1995_40storms/monthly/storms_gridsat_wv_1995-09.nc` is an example file.

## Footprint flag

`fp_flag` says how each storm row's GridSat footprint was found:
0 = pixels with IR < 245 K in the tracked box (standard); 1 = marginal feature, no
GridSat pixel below 245 K, so the coldest pixels in the box are used, as many as the
tracked `pixel_count` (converted to 0.07 deg pixels); 2 = none (the CSV row has no box,
or no valid IR in it); -1 = no GridSat file. `gs_ir_min` / `gs_ir_max` show how cold
the footprint pixels are. Filter on `fp_flag == 0` for the strict definition.

## Repository layout

- top level: the pipeline (see above).
- `figures/`: figure and exploration scripts, and `analysis_notebook.ipynb` (outputs
  cleared), which made the paper sampling figure (`fig_gridsat_sampling_v4.png`) and the
  drying-time figure. The notebook and `shape_case.py` / `fig_sampling.py` point at the
  test-case files (15 Sep 1995); edit the paths at their top to rerun.
  `uth.py` and `uth_global.py` are early UTH explorations with placeholder coefficients;
  the pipeline now uses `wv_uth.py` and the coefficients in `uth_coef/`. `track_gridsat.py` needs tobac.
- `figures/output/`: the figures made during development.
- `test_outputs/sep1995_40storms/`: an end-to-end test run of the current code
  (`run_year.py --months 9 --test-cells 40`) on the 15 Sep 1995 storm subset:
  monthly netCDF, per-step files, QC table and log. GridSat files for 15 Sep had
  `satid_wv`; the other days were older subsets without it, so their platform names
  carry " (nearest)".

## Typhoon rapid intensification (PhD starting material)

The [`typhoon_ri/`](typhoon_ri/) folder holds a first feasibility test of a layered relative-humidity retrieval for the Himawari AHI water vapour bands, for a proposed PhD project on humidity asymmetry and typhoon rapid intensification.
