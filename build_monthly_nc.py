#!/usr/bin/env python3
"""Combine the storm tracking CSV and all GridSat 6.7 um pipeline outputs into
monthly netCDF files, one storm observation (cell x time) per index of `obs`.

Contents of each file (all variables share the `obs` dimension):
  * every column of the original tracking CSV, unchanged (original dtypes)
  * along-track GridSat statistics (footprint, boxes, rings)       [storm_wv_pipeline.py]
  * shape metrics, weighted means and usable-quarter flags          [storm_wv_shape.py]
  * ring profiles      (obs, centre, ring_k)                        [storm_wv_pipeline.py]
  * shell sampling     (obs, shell, sector)                         [storm_wv_shape.py]
  * local evolution    (obs, dt_hours, zone)                        [storm_wv_local.py]
  * control            (obs, dt_hours, zone), same place 3-5 days away [storm_wv_control.py]

A month's file holds the storm observations whose time falls in that month.

Usage:
  python3 build_monthly_nc.py --storms storms.csv --along full_wv.csv \
      --profiles full_wv_profiles.csv --shape full_shape.csv --shells full_shells.csv \
      --local full_local.nc --out monthly/
"""
import argparse, os, sys, datetime as _dt
import re
import numpy as np
import pandas as pd
import xarray as xr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wv_uth

KEY = ["cell", "datetime"]
FILL_F = np.float32(np.nan)

SIZE = r"(3|5|7|9|11)"
# (regex on the variable name, units, long_name); first match wins. Names in the
# prof_/shell_/local_/control_ groups are matched without their prefix.
DESCRIBE = [
    (r"gs_npix", "1", "number of GridSat pixels in the storm footprint"),
    (r"gs_area_km2", "km2", "area of the storm footprint"),
    (r"gs_ir_min", "K", "coldest 11 um (IR) brightness temperature in the footprint"),
    (r"gs_ir_max", "K", "warmest 11 um (IR) brightness temperature in the footprint"),
    (r"wv_valid_frac", "1", "fraction of footprint pixels with a valid 6.7 um value"),
    (r"wv_(min|mean|p10|p50|p90)", "K", "6.7 um brightness temperature in the footprint (all sky): \1"),
    (r"wvmir_max", "K", "largest (6.7 um minus 11 um) brightness temperature difference in the footprint"),
    (r"ot_npix", "1", "number of footprint pixels where 6.7 um is warmer than 11 um (overshooting-top signal)"),
    (r"ot_frac", "1", "fraction of valid footprint pixels where 6.7 um is warmer than 11 um"),
    (r"centroid_lat", "degrees_north", "area-weighted centre of the footprint (on the sphere)"),
    (r"centroid_lon", "degrees_east", "area-weighted centre of the footprint (on the sphere), 0-360"),
    (r"(core|centroid|pt)_wv_wmean", "K", "6.7 um brightness temperature, 1/(d^2+d0^2) weighted mean over the 11x11 box about the \1"),
    (r"(core|centroid|pt)_ir_wmean", "K", "11 um brightness temperature, 1/(d^2+d0^2) weighted mean over the 11x11 box about the \1"),
    (r"(core|centroid|pt)_vza", "degree", "view zenith angle of the \1 pixel from its 6.7 um platform"),
    (r"(core|centroid|pt)_wv_platform", None, "platform that supplied the 6.7 um value of the \1 pixel"),
    (r"core_lat", "degrees_north", "latitude of the coldest footprint pixel (core)"),
    (r"core_lon", "degrees_east", "longitude of the coldest footprint pixel (core), 0-360"),
    (r"core_offset_km", "km", "distance from the track point to the core"),
    (r"core" + SIZE + r"_wv_(mean|min|std)", "K", r"6.7 um brightness temperature in the \1x\1 pixel box about the core: \2"),
    (r"core" + SIZE + r"_ir_mean", "K", r"mean 11 um brightness temperature in the \1x\1 pixel box about the core"),
    (r"pt" + SIZE + r"_wv_(mean|min|std)", "K", r"6.7 um brightness temperature in the \1x\1 pixel box about the track point: \2"),
    (r"pt" + SIZE + r"_ir_min", "K", r"coldest 11 um brightness temperature in the \1x\1 pixel box about the track point"),
    (r"pt" + SIZE + r"_cold_frac", "1", r"fraction of the \1x\1 box about the track point with 11 um < 245 K"),
    (r"pt" + SIZE + r"_in_storm_frac", "1", r"fraction of the \1x\1 box about the track point inside this storm's footprint"),
    (r"wvbt_(\d+)_(\d+)km", "K", r"median clear-sky 6.7 um brightness temperature, \1-\2 km from the footprint edge"),
    (r"clear_frac_(\d+)_(\d+)km", "1", r"clear-sky fraction, \1-\2 km from the footprint edge"),
    (r"wv_platform_frac_(\d+)_(\d+)km", "1", r"fraction of the clear-sky 6.7 um pixels, \1-\2 km from the edge, from wv_platform_\1_\2km"),
    (r"wv_platform_(\d+)_(\d+)km", None, r"platform that supplied most clear-sky 6.7 um pixels, \1-\2 km from the footprint edge"),
    (r"vza_(\d+)_(\d+)km", "degree", r"median view zenith angle of the clear-sky 6.7 um pixels, \1-\2 km from the footprint edge"),
    (r"has_gridsat", "1", "1 if a GridSat file exists for this time, else 0"),
    (r"gs_centroid_lat", "degrees_north", "mean latitude of the footprint pixels (centre of the fitted ellipse)"),
    (r"gs_centroid_lon", "degrees_east", "mean longitude of the footprint pixels (centre of the fitted ellipse), 0-360"),
    (r"gs_a_km", "km", "semi-major axis of the ellipse fitted to the footprint"),
    (r"gs_b_km", "km", "semi-minor axis of the ellipse fitted to the footprint"),
    (r"gs_aspect", "1", "gs_a_km / gs_b_km"),
    (r"gs_orient_deg", "degree", "direction of the ellipse long axis, clockwise from north (0-180)"),
    (r"gs_solidity", "1", "footprint area / area of its convex hull"),
    (r"gs_nfrag", "1", "number of separate (8-connected) parts of the footprint"),
    (r"core_u_over_a", "1", "core position along the ellipse long axis, in units of gs_a_km"),
    (r"core_v_over_b", "1", "core position across the ellipse long axis, in units of gs_b_km"),
    (r"motion_dir_deg", "degree", "direction of storm motion, clockwise from north (towards)"),
    (r"motion_speed_ms", "m s-1", "storm motion speed from the track (centred difference)"),
    (r"(ell|circ)_wv_clear_wmean", "K", r"clear-sky 6.7 um brightness temperature, \1 weighted mean out to 5 storm radii"),
    (r"(ell|circ)_wv_clear_mean", "K", r"clear-sky 6.7 um brightness temperature, \1 plain mean out to 5 storm radii"),
    (r"uth_(\d+)_(\d+)km", "%", r"median clear-sky UTH, \1-\2 km from the footprint edge"),
    (r"(ell|circ)_uth_clear_wmean", "%", r"clear-sky UTH, \1 weighted mean out to 5 storm radii"),
    (r"(ell|circ)_uth_clear_mean", "%", r"clear-sky UTH, \1 plain mean out to 5 storm radii"),
    (r"(ell|circ)_uth_clear_median", "%", r"clear-sky UTH, \1 median out to 5 storm radii"),
    (r"(ell|circ)_wv_clear_median", "K", r"clear-sky 6.7 um brightness temperature, \1 median out to 5 storm radii"),
    (r"(ell|circ)_wv_all_wmean", "K", r"all-sky 6.7 um brightness temperature, \1 weighted mean out to 5 storm radii"),
    (r"(ell|circ)_wv_all_mean", "K", r"all-sky 6.7 um brightness temperature, \1 plain mean out to 5 storm radii"),
    (r"(ell|circ)_clear_frac", "1", r"clear-sky fraction, \1 region out to 5 storm radii"),
    (r"(ell|circ)_clear_wfrac", "1", r"clear-sky fraction, \1 weighted, out to 5 storm radii"),
    (r"(ell|circ)_wv_platform_frac", "1", r"fraction of the \1 clear-sky 6.7 um pixels from \1_wv_platform"),
    (r"(ell|circ)_wv_platform", None, r"platform that supplied most \1 clear-sky 6.7 um pixels"),
    (r"(ell|circ)_vza", "degree", r"median view zenith angle of the \1 clear-sky 6.7 um pixels"),
    (r"wv_platform", None, "platform that supplied most valid 6.7 um pixels in the footprint"),
    (r"wv_platform_frac", "1", "fraction of the footprint 6.7 um pixels from wv_platform"),
    (r"wv_vza", "degree", "median view zenith angle of the footprint 6.7 um pixels, each from its own platform"),
    (r"nq_(.+)", "1", r"number of usable motion quarters (0-4) in shell \1; -1 = not sampled"),
    (r"qmask_(.+)", "1", r"usable quarters in shell \1 as bits: 1 front_left, 2 front_right, 4 rear_left, 8 rear_right; -1 = not sampled"),
    # grouped variables (prefix removed)
    (r"G:n", "1", "number of valid 6.7 um pixels in the square ring"),
    (r"G:wv_mean", "K", "mean 6.7 um brightness temperature (all sky)"),
    (r"G:wv_std", "K", "standard deviation of 6.7 um brightness temperature (all sky)"),
    (r"G:ir_mean", "K", "mean 11 um brightness temperature"),
    (r"G:npix", "1", "number of GridSat pixels in the zone"),
    (r"G:n_clear", "1", "number of clear-sky pixels with valid 6.7 um in the zone"),
    (r"G:wv_clear", "K", "median clear-sky 6.7 um brightness temperature in the zone"),
    (r"G:uth_clear", "%", "median clear-sky UTH in the zone"),
    (r"G:wv_allsky", "K", "median all-sky 6.7 um brightness temperature in the zone"),
    (r"G:wv_platform_frac", "1", "fraction of the clear-sky 6.7 um pixels from wv_platform"),
    (r"G:wv_platform", None, "platform that supplied most clear-sky 6.7 um pixels in the zone"),
    (r"G:vza", "degree", "median view zenith angle of the clear-sky 6.7 um pixels, each from its own platform"),
    (r"G:wv_vza", "degree", "median view zenith angle of the footprint 6.7 um pixels"),
    (r"G:clear_frac", "1", "fraction of zone pixels that are clear sky"),
    (r"G:cold_frac", "1", "fraction of zone pixels with 11 um < 245 K"),
    (r"G:self_frac", "1", "fraction of zone pixels inside this storm's footprint at that time"),
    (r"G:other_frac", "1", "fraction of zone pixels inside other storms' footprints"),
    (r"G:q_usable", "1", "1 = usable quarter, 0 = not usable, missing = sector is not a quarter"),
    (r"G:shift_days", "day", "control day minus storm day (control sampled at the same clock time)"),
]


def describe(name):
    for pat, units, text in DESCRIBE:
        m = re.fullmatch(pat, name)
        if m:
            out = {"long_name": m.expand(text)}
            if units is not None:
                out["units"] = units
            return out
    return {}


GS_GEO = "satid_wv, satname, satlon, satlat"
IR_GEOM = re.compile(r"(gs_npix|gs_area_km2|fp_flag|gs_(centroid_lat|centroid_lon|a_km|b_km|aspect|orient_deg|"
                     r"solidity|nfrag)|centroid_lat|centroid_lon|core_lat|core_lon|core_offset_km|"
                     r"core_u_over_a|core_v_over_b|.*cold_frac|.*in_storm_frac|.*self_frac|.*other_frac|.*npix)")


def source_variable(name, units=None):
    """GridSat input variable(s) behind a derived variable, or None."""
    if "wv_platform" in name or name.endswith("vza") or name.startswith("vza_"):
        return GS_GEO
    if name in ("wvmir_max", "ot_npix", "ot_frac"):
        return "irwvp, irwin_cdr"
    if re.search(r"(^|_)ir_(min|max|mean|wmean)$", name):
        return "irwin_cdr"
    if units == "K" and "wv" in name:
        return "irwvp"
    if "uth" in name:
        return "irwvp, satid_wv, satname, satlon, satlat"     # BT and the coefficients of its satellite
    if re.search(r"clear|^nq_|^qmask_|q_usable", name):
        return "irwin_cdr, irwvp"            # clear sky = IR test + valid 6.7 um
    if name in ("wv_valid_frac", "prof_n"):
        return "irwvp"
    if IR_GEOM.fullmatch(name):
        return "irwin_cdr"
    return None


def read_csv(path):
    df = pd.read_csv(path, low_memory=False)
    if "datetime" in df:
        df["datetime"] = pd.to_datetime(df["datetime"], format="mixed")
    return df


def obs_frame(storms, along, shape):
    """One row per storm observation: original columns first, then derived ones."""
    orig_cols = list(storms.columns)
    base = storms.copy()
    new_along = [c for c in along.columns if c not in orig_cols]
    base = base.merge(along[KEY + new_along], on=KEY, how="left")
    new_shape = [c for c in shape.columns if c not in base.columns]
    base = base.merge(shape[KEY + new_shape], on=KEY, how="left")
    return base, orig_cols, new_along + new_shape


def to_cube(long, index_cols, dims, values, obs_index):
    """Long table -> DataArrays on (obs, *dims), aligned with obs_index (cell, datetime)."""
    if long is None or long.empty:
        return {}
    long = long.merge(obs_index, on=KEY, how="inner")
    cube = long.set_index(["obs"] + dims)[values].to_xarray()
    return {v: cube[v] for v in values}


def build_month(month, obs, orig_cols, derived_cols, profiles, shells, local, attrs, control=None):
    obs = obs.sort_values(KEY).reset_index(drop=True)
    obs["obs"] = np.arange(len(obs))
    idx = obs[KEY + ["obs"]]
    ds = xr.Dataset(coords={"obs": obs["obs"].values})
    enc = {}
    for c in orig_cols + derived_cols:
        col = obs[c]
        if c == "datetime":
            ds["datetime"] = ("obs", col.values)
            ds["datetime"].attrs["long_name"] = "observation time (CSV column 'datetime')"
            ds["datetime"].attrs["source"] = "tracking CSV"
            continue
        if not pd.api.types.is_numeric_dtype(col) and not pd.api.types.is_bool_dtype(col):
            txt = col.astype(object).where(col.notna(), "").astype(str)
            width = max(1, int(txt.str.len().max() or 1))
            ds[c] = ("obs", txt.values.astype(f"S{width}") if c not in orig_cols
                     else np.asarray(txt, dtype=object))
        elif c in orig_cols:
            ds[c] = ("obs", col.to_numpy())                  # original values, original dtype
        elif c.startswith(("nq_", "qmask_")):
            ds[c] = ("obs", col.fillna(-1).astype("int8").values)     # 0-4 / 0-15; -1 = not sampled
            ds[c].attrs["flag_note"] = "-1 = storm not sampled (no GridSat footprint)"
        elif c == "fp_flag":
            ds[c] = ("obs", col.fillna(-1).astype("int8").values)
            ds[c].attrs.update(long_name="how the GridSat footprint was found", units="1",
                               flag_values=np.array([-1, 0, 1, 2], np.int8),
                               flag_meanings="no_gridsat_file standard_ir_lt_245K marginal_coldest_pixels_in_box none",
                               comment="0: footprint = GridSat IR < 245 K in the tracked box. 1: no such pixel, so "
                                       "the coldest GridSat pixels in the padded tracked box are used, as many as "
                                       "the tracked pixel_count converted to GridSat pixels; gs_ir_min/gs_ir_max "
                                       "show how warm they are. 2: none - the tracking row has no bounding box "
                                       "(min/max lat/lon missing) or no valid IR in it.")
        elif c in ("gs_npix", "gs_nfrag", "ot_npix"):
            ds[c] = ("obs", col.fillna(-1).astype("int32").values)
            ds[c].attrs["flag_note"] = "-1 = missing"
        else:
            ds[c] = ("obs", col.astype("float32").values)
        ds[c].attrs.update(describe(c))
        ds[c].attrs["source"] = "tracking CSV" if c in orig_cols else "GridSat pipeline"
    # ring profiles
    for v, da in to_cube(profiles, None, ["centre", "k"], ["n", "wv_mean", "wv_std", "ir_mean"], idx).items():
        ds[f"prof_{v}"] = da.reset_coords(drop=True).reindex(obs=ds.obs).rename(k="ring_k")
    # shells
    for v, da in to_cube(shells, None, ["shell", "sector"],
                         ["npix", "n_clear", "wv_clear", "uth_clear", "wv_platform", "wv_platform_frac", "vza",
                          "wv_allsky", "clear_frac", "cold_frac", "other_frac", "q_usable"], idx).items():
        ds[f"shell_{v}"] = da.reset_coords(drop=True).reindex(obs=ds.obs)
    # local evolution and same-place control (point -> obs by cell and t0)
    for prefix, cube in (("local", local), ("control", control)):
        if cube is None:
            continue
        pts = pd.DataFrame({"cell": cube.cell.values.astype(int),
                            "datetime": pd.to_datetime(cube.t0.values), "pi": np.arange(cube.sizes["point"])})
        m = pts.merge(idx, on=KEY, how="inner")
        if len(m):
            sub = cube.isel(point=m.pi.values)
            if "shift_days" in sub.coords:
                sd = pd.Series(sub.shift_days.values.astype(int), index=m.obs.values)
                ds[f"{prefix}_shift_days"] = ("obs", sd.reindex(ds.obs.values).fillna(-99).astype("int8").values)
                ds[f"{prefix}_shift_days"].attrs.update(describe("G:shift_days"), flag_note="-99 = no control sample")
            sub = sub.reset_coords(drop=True).assign_coords(point=m.obs.values).rename(point="obs")
            for v in sub.data_vars:
                ds[f"{prefix}_{v}"] = sub[v].reindex(obs=ds.obs)
    for v in ds.data_vars:
        if v.startswith(("prof_", "shell_", "local_", "control_")) and not v.endswith("shift_days"):
            if v.endswith("wv_platform"):
                ds[v] = ds[v].fillna(b"").astype("S24") if ds[v].dtype.kind == "S" else \
                    ds[v].astype(object).where(ds[v].notnull(), "").astype("S24")
            else:
                ds[v] = ds[v].astype("float32")
            ds[v].attrs.update(describe("G:" + v.split("_", 1)[1]))
        if ds[v].dtype.kind == "f":
            enc[v] = {"zlib": True, "complevel": 4, "_FillValue": FILL_F if ds[v].dtype == np.float32 else np.nan}
        elif ds[v].dtype.kind in "iu":
            enc[v] = {"zlib": True, "complevel": 4, "_FillValue": None}   # keep integers as integers
        elif ds[v].dtype.kind == "S":
            enc[v] = {"zlib": True, "complevel": 4}
    for v in ds.data_vars:
        if ds[v].attrs.get("source") != "tracking CSV":
            sv = source_variable(v, ds[v].attrs.get("units"))
            if sv:
                ds[v].attrs["source_variable"] = sv
            if (sv in ("irwvp", "irwvp, satid_wv, satname, satlon, satlat") and ("clear" in v or "uth" in v)) \
                    or v.startswith("wvbt_"):
                ds[v].attrs["pixel_selection"] = ("clear-sky pixels only: 5x5 minimum of irwin_cdr >= 260 K "
                                                  "and a valid irwvp value")
    ds.attrs.update(attrs)
    ds.attrs["month"] = month
    ds.attrs["n_obs"] = len(obs)
    return ds, enc


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--storms", required=True); p.add_argument("--along", required=True)
    p.add_argument("--profiles"); p.add_argument("--shape"); p.add_argument("--shells"); p.add_argument("--local"); p.add_argument("--control")
    p.add_argument("--out", default="monthly")
    p.add_argument("--label", help="write every observation into one file named by this label "
                                   "(e.g. 1995-09) instead of splitting by calendar month")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    storms = read_csv(a.storms)
    along = read_csv(a.along)
    shape = read_csv(a.shape) if a.shape else pd.DataFrame(columns=KEY)
    profiles = read_csv(a.profiles) if a.profiles else None
    shells = read_csv(a.shells) if a.shells else None
    local = xr.open_dataset(a.local).load() if a.local else None
    control = xr.open_dataset(a.control).load() if a.control and os.path.exists(a.control) else None
    obs, orig_cols, derived = obs_frame(storms, along, shape)
    attrs = {
        "title": "Tracked convective storms with GridSat-B1 6.7 um water vapour sampling",
        "storm_source": os.path.basename(a.storms),
        "gridsat": "GridSat-B1 v02r01 (NOAA NCEI), irwin_cdr and irwvp",
        "humidity_note": "Clear-sky UTH (uth*, %RH over liquid) is computed per pixel before any statistics, "
                         "with the coefficients of the satellite that supplied the pixel at its view zenith "
                         "angle. The 6.7 um brightness temperatures, platform (wv_platform*) and view zenith "
                         "angle (vza*) are kept, so UTH can be recomputed offline with other coefficients.",
        "uth_method": wv_uth.describe(),
        "footprint_threshold_K": 245.0, "clear_sky_threshold_K": 260.0,
        "created": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
        "conventions_note": "Variables from the tracking CSV keep their original names and values; "
                            "-1 = missing for integer flags; float variables use NaN.",
    }
    if a.label:
        groups = [(a.label, obs)]
    else:
        groups = [(m.strftime("%Y-%m"), g) for m, g in obs.groupby(obs["datetime"].dt.to_period("M"))]
    for month, grp in groups:
        ds, enc = build_month(str(month), grp, orig_cols, derived, profiles, shells, local, attrs, control)
        path = os.path.join(a.out, f"storms_gridsat_wv_{month}.nc")
        ds.to_netcdf(path, encoding=enc)
        print(f"{path}: {len(grp)} obs, {os.path.getsize(path) / 1e6:.1f} MB, {len(ds.data_vars)} variables")


if __name__ == "__main__":
    main()
