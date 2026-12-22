# Background reading

Papers behind the storm_chasers project, with what each one means for the pipeline and
the analysis. The study guide's reading list has the core papers for the student; this
file keeps the longer notes. PDFs are not stored in the repository (copyright and
licences differ); follow the DOI.

## The storm database itself

**Selevich, Y. (2025).** *Developing a global, multi-decadal (1983–2017) convection
tracking database utilizing ISCCP HXG data.* MSc thesis, City College of New York (CUNY
Academic Works, cc_etds_theses/1198). Advisor Z. J. Luo.

- The source of our tracking CSVs: tobac run on ISCCP H-series HXG infrared brightness
  temperature (0.1°, 3-hourly, July 1983 – June 2017). Features are cold regions below
  245 K refined at 220 K (thresholds after Machado et al. 1998); segmentation at 245 K;
  linking with trackpy (`predict`, `v_max = 30`, `time_cell_min = 180`).
- About 67 million features in 18.6 million cells (3.6 features per cell). Table 1 of
  the thesis defines the 54 columns in our CSVs (`pixel_count`, `min_lat`…`max_lon`,
  `wind_speed` and `wind_dir` = system motion, `lifetime_hours`, ellipse parameters).
- For us: the footprint fallback (`FALLBACK_AREA_RATIO = (0.1/0.07)²`) converts HXG pixel
  counts to GridSat pixels; `wind_dir` defines the front and rear sectors; a known HXG
  data gap in July 2014 lowers counts in every region (not in our 1995–2000 years).
- Caveats the author lists: 3-hourly 0.1° data miss small, short-lived storms; IR only;
  fixed thresholds. Mean midlatitude radii come out larger than tropical radii, partly a
  sampling effect. One day processed with MERGIR (4 km, 30 min) and Himawari-8 (2 km,
  10 min) gives 2× and 30× more cells, smaller and shorter-lived: storm statistics
  depend strongly on resolution, so our E and L belong to this database's definition.

## Life cycles of the storms we track

**Vant-Hull, B., Rossow, W. B., and Pearl, C. (2016).** Global comparisons of regional
life cycle properties and motion of multiday convective systems: tropical and
midlatitude land and ocean. *J. Climate*, 29, 5837–5858.
[doi:10.1175/JCLI-D-15-0698.1](https://doi.org/10.1175/JCLI-D-15-0698.1)

- The predecessor dataset (ISCCP CT, 30 km, 1984–2006, same 245 K / 220 K thresholds).
  Lifetimes are exponentially distributed; multiday systems have a lower size limit of
  about 200 km equivalent radius.
- Merges outnumber splits about 20:1, and most systems longer than a day are "tribes"
  of merged cells. Our cells can therefore grow by merging, which inflates area × lifetime
  (our energy proxy E) for long-lived systems. Worth a sensitivity test.
- Area changes by less than a factor of two over a multiday life, while cloud-top
  temperature cycles diurnally (land coldest in the afternoon, ocean in the morning).
  The diurnal cycle can alias into a 3-hourly drying curve: compare morning and
  afternoon storms.
- Max radius vs lifetime is only weakly linear beyond a day: E built from area and
  lifetime mixes two partly independent quantities.

## What happens to the anvil and the moisture

**Gasparini, B., Sullivan, S. C., Sokol, A. B., Kärcher, B., Jensen, E., and Hartmann,
D. L. (2023).** Opinion: Tropical cirrus – from micro-scale processes to climate-scale
impacts. *Atmos. Chem. Phys.*, 23, 15413–15444.
[doi:10.5194/acp-23-15413-2023](https://doi.org/10.5194/acp-23-15413-2023)

- Anvil cirrus outlive the convection that made them; their decay is set by
  sedimentation and slow sublimation at cold temperatures, and radiatively driven
  in-cloud circulations can extend their life. This is the physical basis of our
  alternative hypothesis (α > 0: bigger storms → longer-lived anvils → slower drying).
- Clear-sky radiative cooling drives subsidence and sets the convective detrainment
  level near 220 K (the fixed-anvil-temperature argument): the basis of H0.
- IR storm tracking only sees the developing and mature anvil; thin anvils (optical
  depth below about 3) are hard to separate. Our clear-sky test can let such cirrus
  through, which is the likely cause of UTH above 100 % near storms.
- Recommends Lagrangian (storm-following) views over Eulerian snapshots; our local
  zones are Eulerian by design, so state that choice explicitly.

## Using GridSat-B1 over decades

**Zhu, K., Su, H., and Zhai, C. (2026).** A significant drop in tropical cyclones'
lifespan in the Pacific over the past 40 years. *npj Clim. Atmos. Sci.*, 9, 210.
[doi:10.1038/s41612-026-01477-7](https://doi.org/10.1038/s41612-026-01477-7)

- Tropical cyclone duration (IBTrACS, 1982–2024) fell by 13 ± 6 h per decade in the
  Northeast Pacific and 7 ± 6 h per decade in the Northwest Pacific, mostly through
  shorter tracks as genesis moves poleward.
- They checked GridSat-B1 brightness temperature for spurious trends (background
  variability and cold clouds below 210 K and 250 K): no significant trend except
  −0.02 K per year for clouds below 210 K in the Northwest Pacific. Useful evidence
  that GridSat-B1 IR is stable enough for multi-year storm statistics.
- Methods to reuse for 1995–2000 comparisons: OLS trends with significance from an
  effective sample size based on lag-1 autocorrelation of residuals.
- Tropical cyclones are a small, long-lived subset of our cells; if their lifespans
  change, E changes too. Flag cells that match IBTrACS tracks before fitting α.

## Other ways to find deep convection

**Xiong, X., Liu, X., Jiang, X., Wu, W., Lei, L., Yang, Q., and Jang, H.-S. (2026).**
Detection and characterization of deep convective clouds over the Tibetan Plateau and
Asian Monsoon regions using hyperspectral infrared sounders. *Front. Remote Sens.*, 7,
1839965. [doi:10.3389/frsen.2026.1839965](https://doi.org/10.3389/frsen.2026.1839965)

- A deep-convective-cloud index from the inverted ozone band at 9.6 µm in CrIS spectra
  (H-index > 3.5 K ≈ tops above 250 hPa ≈ BT11 < 220 K; > 11.5 K ≈ above 150 hPa).
  Not available for 1995–2000 (their CrIS record starts in 2013), but confirms that a 220 K window
  threshold is a reasonable deep-convection boundary and that BT11 < 230 K includes
  much long-lived non-convective high cloud.
- Deep convection over the Tibetan Plateau is fewer in El Niño years (2015, 2019) and
  more in La Niña (2022): a reminder that the 1997–98 El Niño will shift where our
  storms are, so compare years region by region.
- Nighttime (01:30) deep clouds exceed daytime (13:30) over the plateau: another sign
  that sampling time matters.

## Linking the moist footprint to radiation

**Li, D., Wang, T., Du, Y., Leng, W., Chen, L., and Zhang, W. (2026).** A
high-resolution, multi-decadal outgoing longwave radiation product from MODIS: algorithm
and product. *Big Earth Data*, 10(3), 2057–2080.
[doi:10.1080/20964471.2026.2679327](https://doi.org/10.1080/20964471.2026.2679327);
data: [doi:10.11888/Atmos.tpdc.301403](https://doi.org/10.11888/Atmos.tpdc.301403)

- LessRad OLR: hourly, 0.05°, March 2000 – May 2024, from MODIS (including the 6.77 µm
  water-vapour band) with CERES SYN as the diurnal template. Monthly RMSE against CERES
  EBAF about 2.4 W m⁻²; hourly about 5.7 W m⁻².
- A route to a radiative version of our result: the clear-sky OLR anomaly that goes with
  the moist footprint, and how long it lasts. Only from 2000, so it needs tracking years
  after our 1995–2000 set.
- Caution: hourly errors are largest in deep-convective regions because the diurnal shape
  comes from the CERES template between MODIS overpasses, which is exactly where our
  storms are.
