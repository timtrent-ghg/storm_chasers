# typhoon_ri — satellite humidity and typhoon rapid intensification

Starting material for a proposed PhD project on whether the distribution of mid- and
upper-tropospheric humidity around a typhoon, as seen from satellites, helps predict the
onset of rapid intensification. Notes on the main papers are in
[`../docs/background_typhoon_ri.md`](../docs/background_typhoon_ri.md).

## Feasibility test: a layered RH retrieval for Himawari AHI

A first test, on simulated data, of an ARPIA-type statistical retrieval of layer-mean
relative humidity from the Himawari-8/9 AHI water vapour bands. ARPIA is the method of the
Megha-Tropiques SAPHIR level 2 product (Sivira et al. 2015; Brogniez et al. 2016).
This is a starting point, not a result.

| Step | Script | Output |
|---|---|---|
| 1 | `simulate_ahi.py` | `work/ahi_sim.npz`: clear-sky AHI bands 8, 9, 10, 13 at VZA 0–60°, true layer RH, mean humidity weighting functions |
| 2 | `retrieval_test.py` | `work/retrieval_test.npz` and the results table |
| 3 | `make_figures.py` | `figures/ahi_figureC_layers.png`, `figures/ahi_layer_rh_test.png` |

Settings (all in `common.py` and `retrieval_test.py`):

- **Profiles:** NWP SAF ECMWF 137-level diverse profiles (the humidity-sampled subset used in
  `../uth_coef`), sea only, latitude 35° S–35° N, surface pressure above 950 hPa: 1862 profiles.
- **Radiative transfer:** RTTOV 13.1, `rtcoef_himawari_9_ahi_o3co2.dat`, clear sky, emissivity 1,
  skin temperature = lowest-level air temperature (as in `../uth_coef/simulate.py`).
- **Layers:** 150–300, 300–450, 450–600 hPa, and 600–900 hPa marked low confidence. Layer RH is
  the pressure-weighted mean RH over liquid water, capped at 100 %.
- **Noise:** 0.3 K Gaussian per band (an assumption), 10 noisy copies of each profile.
- **Model:** for each layer, additive penalized cubic splines for the mean and a second additive
  model for ln(residual²) for the spread (a Gaussian GAMLSS). Brightness temperatures are
  standardized for each viewing angle. Retrievals are clipped to 0–100 %.
- **Test:** 2/3 of the profiles for training, 1/3 for testing (split by profile, seed 1).

### Results on the test profiles

| Layer (hPa) | Bias (%RH) | Error SD (%RH) | R | SD of true RH (%RH) | Errors within ±1σ |
|---|---|---|---|---|---|
| 150–300 | 0.4 | 7.8 | 0.91 | 18.6 | 68 % |
| 300–450 | −0.3 | 7.5 | 0.96 | 25.7 | 66 % |
| 450–600 | 0.4 | 10.8 | 0.93 | 30.4 | 70 % |
| 600–900 (low confidence) | 0.7 | 15.2 | 0.78 | 24.2 | 70 % |

The mean weighting functions peak at about 311 hPa (band 8), 349 hPa (band 9) and 494 hPa
(band 10), so three layers above 600 hPa are usable and little signal comes from below 750 hPa.

![Layers and weighting functions](figures/ahi_figureC_layers.png)
![Retrieval test](figures/ahi_layer_rh_test.png)

### What this test leaves out

The test is optimistic. Before the retrieval is used on real data:

1. Train on profiles that are clear in the infrared, or that have cloud only below the
   weighting functions. Only 145 of the profiles have no cloud in the column, which is too few.
2. Bias-correct the observed AHI brightness temperatures against RTTOV.
3. Use a transform (for example, logit) so that RH stays between 0 and 100 %.
4. Add radiosonde or ERA5 profiles from the western North Pacific.
5. Validate on real AHI clear-sky pixels near radiosonde stations, and against GRAS and COSMIC-2.

## Running it

Needs RTTOV 13 with the Python wrapper (`pyrttov`) and the AHI coefficient file, the ECMWF
137-level profiles, and `numpy`, `scikit-learn` and `matplotlib`. Paths use the same
environment variables as `../uth_coef`:

```bash
export RTTOV_DIR=/path/to/rttov131
export PROFILES_Q=/path/to/q_subset.npz
export PROFILES137_DIR=/path/to/profiles137     # holds readsaf137.f90
cd typhoon_ri
python simulate_ahi.py      # about 10 s
python retrieval_test.py    # about 10 s
python make_figures.py
```

`AHI_COEF` overrides the coefficient file and `TYPHOON_RI_WORK` the output folder (default
`typhoon_ri/work/`, not committed).

## References

- Brogniez, H., et al. (2016). *J. Atmos. Oceanic Technol.*, 33, 1005–1022. https://doi.org/10.1175/JTECH-D-15-0237.1
- Lang, T., et al. (2020). *Sci. Data*, 7, 218. https://doi.org/10.1038/s41597-020-0560-1
- Lee, S. J., Ahn, M.-H., and Chung, S.-R. (2017). *Remote Sens.*, 9, 1294. https://doi.org/10.3390/rs9121294
- Saunders, R., et al. (2018). *Geosci. Model Dev.*, 11, 2717–2737. https://doi.org/10.5194/gmd-11-2717-2018
- Sivira, R. G., et al. (2015). *Atmos. Meas. Tech.*, 8, 1055–1071. https://doi.org/10.5194/amt-8-1055-2015
