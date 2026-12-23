# Background reading: typhoon rapid intensification PhD

Papers for the proposed Leicester PhD (C. Liang) on satellite humidity and rapid
intensification (RI) of western North Pacific typhoons. The project would build a
typhoon-centred archive on the storm_chasers pipeline (see `background_reading.md` for
the convective-storm papers). PDFs are not stored here; follow the DOI.

## RI is becoming more common, so the base rate moves

**Bhatia, K., et al. (2022).** A potential explanation for the global increase in
tropical cyclone rapid intensification. *Nat. Commun.*, 13, 6626.
[doi:10.1038/s41467-022-34321-6](https://doi.org/10.1038/s41467-022-34321-6)

- The RI ratio (24-h changes over 30 kt / all 24-h changes) rose over 1982–2017 in
  IBTrACS and the homogenised ADT-HURSAT record (built from GridSat-B1's ISCCP B1
  imagery); the West Pacific trend is significant in both and lies outside HiFLOR
  natural variability.
- Storm-local ERA5 environments (vertically averaged RH at 850/700/600 hPa, 850–200 hPa
  shear, SST, potential intensity, all within 5° after removing the vortex by spectral
  filtering) became more favourable. RI probability climbs from about 1–2 % with no
  favourable thresholds met to roughly 13–25 % with all four, depending on basin.
- Tropical-mean RH trends have **opposite signs in ERA5 and MERRA-2**: reanalysis
  humidity is not reliable for trends, a strong argument for an observed humidity record.
- For the PhD: a train-on-early, test-on-late split sees a rising RI base rate, so
  calibration can drift for reasons unrelated to humidity. Include the base rate (or
  year) in the baseline and report calibration by period.

## The environment annulus and the vortex both matter

**Fischer, M. S., Reasor, P. D., Dunion, J. P., and Rogers, R. F. (2025).** Are rapidly
intensifying tropical cyclones associated with unique vortex and convective
characteristics? *Mon. Wea. Rev.*, 153, 183–.
[doi:10.1175/MWR-D-24-0118.1](https://doi.org/10.1175/MWR-D-24-0118.1)

- Airborne Doppler radar composites (TC-RADAR, mainly North Atlantic): RI storms have
  anomalously tall, narrow, vertically aligned vortices (tilt mostly under about 25 km),
  stronger upper-level ascent and more convective bursts in the inner core than slowly
  or non-intensifying storms of the same intensity.
- Their ventilation proxy VP = shear × (100 − RHLO) / MPI uses RHLO, the 850–700 hPa RH
  **averaged in a 200–800 km annulus** — the same annulus as the PhD outline. Larger
  vortex favourability and smaller VP each add information.
- For the PhD: the baseline must contain this annulus-mean humidity (from SHIPS or
  ERA5), so the test is whether the *contrast* adds skill beyond it. Vortex structure is
  a second, independent control on RI that the environment alone cannot capture; an IR
  proxy for it belongs in the baseline.

## Inner-core convective organisation as an early signal

**Tang, B., Wu, Z., Zhao, D., Wu, Q., Gui, X., and Wei, X. (2026).** Early signals of
convective development and structural evolution for extremely rapid intensification of
typhoon Kajiki (2025). *Environ. Res. Lett.*, 21, 164006.
[doi:10.1088/1748-9326/ae9562](https://doi.org/10.1088/1748-9326/ae9562)

- One South China Sea case (27 m s⁻¹ in 24 h). Himawari-9 10-min IR: convective bursts
  (TBB < 210 K and cooling ≤ −5 K per scan) and TBR, the outer-to-inner mean
  brightness-temperature ratio with regions scaled by RMW and R34. TBR rose before the
  wind did; the fastest intensification occurred with TBR > 1.15 and fullness > 0.60.
- Environment was favourable throughout: weak 200–850 hPa shear (about 5 m s⁻¹ in the
  200–800 km annulus), SST 29–30 °C, a strong low-level moisture channel; FY-4B 6.25 µm
  imagery and AMVs show strong upper-level outflow.
- For the PhD: a size-adaptive (RMW/R34-scaled) annulus is a sensible alternative to a
  fixed 200–800 km ring, and an IR inner-core organisation metric like TBR (computable
  from GridSat-B1 every 3 h back to the 1980s) should sit in the baseline, so humidity
  is tested beyond convective structure. Single case: an illustration, not evidence.

## Signals that coincide with RI are not necessarily precursors

**Li, Z.-L., and Wu, X.-R. (2026).** Wave signals from rapidly intensifying typhoons mark
vortex adjustment rather than robust ionospheric coupling. *Geophys. Res. Lett.*, 53,
e2026GL124302. [doi:10.1029/2026GL124302](https://doi.org/10.1029/2026GL124302)

- 75 western North Pacific RI events, 2018–2023, with the **same first-crossing
  definition** as the outline (first time a 24-h increase reaches 30 kt, IBTrACS USA
  agency winds). ERA5 upper-tropospheric perturbations strengthen at onset but give
  almost no discrimination of future RI (oriented AUC 0.50–0.54), while current
  intensity alone gives 0.61 against matched controls.
- Their evaluation is a ready template: oriented AUC with label-permutation
  significance, storm-block bootstrap intervals, and non-RI controls matched by season,
  location and current intensity (at most three origins per control storm).
- Lesson: a quantity that changes with RI may be a response, not a cause. The outline's
  6-h lookback before each forecast time already guards against this; keep it strict.
- Uses **FYSATTY v1.0**, a western North Pacific typhoon dataset from Fengyun
  geostationary imagery over two decades (Lu et al. 2026, *Adv. Atmos. Sci.*, 43,
  1741–1751; [doi:10.57760/sciencedb.j00264.00013](https://doi.org/10.57760/sciencedb.j00264.00013)).
  Check it, with TC-PRIMED and HURSAT, before claiming a new typhoon-centred archive.
