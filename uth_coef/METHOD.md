# UTH coefficients for GridSat irwvp: method

UTH [%] = exp(a + b · BT), with a and b for each sensor and view zenith angle (VZA).
The pipeline applies them per pixel in `wv_uth.py`.

## Files

| File | Contents |
|---|---|
| `uth_coefficients_lat60.csv` | 57 sensors, VZA 0–70° every 5°, training \|lat\| ≤ 60° (pipeline default) |
| `uth_coefficients_lat30.csv` | the same, training \|lat\| ≤ 30° (FIDUCEO's choice; smaller scatter, see below) |
| `make_coefs_all.py` | produces the tables; `save_truth.py` saves the training UTH for figures |
| `simulate.py`, `read137.py`, `uth_fiduceo.py` | RTTOV runs, profile reader, UTH definition and fits |
| `validate_hirs.py` | comparison with FIDUCEO's published HIRS coefficients |
| `RTTOV_BUILD_NOTES.md`, `rttov_bpr_init.F90` | how to build RTTOV 13.1 with gfortran 13 and Python ≥ 3.10 |

Columns: `sensor, family, file, rttov_ch, orig_ch, wavenumber, wavelength_um, method, vza,
iwv1, iwv2, grid_edge, z_top_km, z_bot_km, bt_median, a, b, n, rmsd_ln, sd_pct, bias_pct,
sd_rel, bias_rel`. a is for UTH in % (subtract ln 100 for a fraction).

## 1. Training profiles

* NWP SAF ECMWF 137-level diverse profiles (Eresmaa & McNally 2014), humidity-sampled
  subset, corrected release (no December 2013 temperature corruption).
* \|lat\| ≤ 30° gives 2812 profiles (as FIDUCEO), \|lat\| ≤ 60° gives 4398.
* FIDUCEO surface filter: AMSU-B (NOAA-15, emissivity 0.6, nadir) 183 ± 7 GHz must be
  warmer than 183 ± 1 GHz. Leaves 2799 (tropics) and 4234 (±60°).

## 2. RTTOV 13.1

* `rttov13pred54L` `_o3co2` coefficient files; one water-vapour channel per sensor, the
  one nearest 6.7 µm (SEVIRI 6.2, ABI/AHI 6.9, VAS 6.7, HIRS channel 12).
* Profile T, q (kg/kg, floor 10⁻⁹), ozone on 137 levels; reference CO₂; `AddInterp`,
  `ApplyRegLimits`. 2 m q from dewpoint (Murphy & Koop 2005, liquid). Skin temperature =
  lowest-level air temperature; emissivity 1 (infrared); surface type sea; clear sky.
* VZA 0–70° in 5° steps (local zenith angle).

## 3. UTH truth (Lang et al. 2020)

Mean relative humidity over liquid water (Murphy & Koop 2005), by height, between z₁ and
z₂, where the water vapour column integrated down from the top of the atmosphere reaches
IWV₁ and IWV₂. Heights by hypsometric integration with virtual temperature.

## 4. Layer and fit

* Thresholds: 28 values of IWV₁ (0.002–0.08 kg m⁻²) × 36 of IWV₂ (0.1–6 kg m⁻²), log
  spaced. For each pair, OLS of ln(UTH) on BT; the pair with the smallest RMSD of ln(UTH)
  is kept.
* `hirs_layer`: thresholds optimised for NOAA-12 HIRS channel 12 at each VZA, used for
  every sensor (one UTH definition for all). `own_layer`: optimised per sensor.
* Final fit: Theil–Sen of ln(UTH[%]) on BT (2000-profile random subsample for speed).
  exp(a + b·BT) is the median UTH for that BT.
* Statistics: RMSD of ln(UTH); SD and mean of fitted minus true UTH for UTH ≤ 80 %.

## 5. Validation

NOAA-12 HIRS channel 12 (standard response file) reproduces FIDUCEO's published HIRS
UTH (`regr_params_hirs.xml`, CDR_UTH repository) within 0.3–1.2 %RH at 240 K at all
scan positions from nadir to 49.5°. The "shifted" response file is 3–6 %RH low.

## 6. Which coefficients to apply to GridSat irwvp

GridSat's irwvp is not each satellite's raw channel. Evidence from 15 September 1995:

| Satellite boundary | BT jump, raw channels (RTTOV) | BT jump in GridSat |
|---|---|---|
| GMS-5 − Meteosat-5 | +7.6 K | 0.0 K |
| Meteosat-5 − GOES-8 | −1.5 K | −0.1 K |
| GOES-8 − GMS-5 | −6.0 K | −2.8 K |

With each satellite's own coefficients, the median clear-sky UTH 0–100 km from storms
in a 40-storm September test was 109 % for GMS-5 (49 % of values above 100 %), against
51 % for GOES-8 and 39 % for Meteosat-5. With NOAA-14 HIRS coefficients for every
satellite it was 52, 49 and 44 %. The GridSat documentation describes intercalibration
of irwvp against HIRS channel 12. The pipeline therefore uses NOAA-14 HIRS channel 12
for all satellites by default (`--uth-reference`). Check this for other years: the
reference HIRS changed over time, and HIRS/3 and HIRS/4 moved channel 12 to 6.5 µm.

## 7. Limits

* Training to ±60° adds a latitude bias: about −3 %RH in the tropics and +4 %RH
  (up to +9) at 30–60°, scatter 5 and 9 %RH. Tropical training: about 4 %RH, no bias.
  For storms within 30°, `--uth-coefs uth_coef/uth_coefficients_lat30.csv` is better.
* FY-2 channels see low in the troposphere; their own optimal layer reaches the bottom
  of the search range.
* Only Meteosat-3, Meteosat-5, GOES-8 and GMS-5 are confirmed in GridSat files so far.
* UTH above 100 % occurs near storms (thin cirrus passing the clear-sky test). Values
  between 100 and 200 % are kept. Values above 200 % (clear-sky BT below about 227 K at
  nadir) are cloud or bad 6.7 um pixels and are set to missing (STORM_UTH_MAX).
