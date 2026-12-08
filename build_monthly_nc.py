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

A month's file holds the storm observations whose time falls in that month.

Usage:
  python3 build_monthly_nc.py --storms storms.csv --along full_wv.csv \
      --profiles full_wv_profiles.csv --shape full_shape.csv --shells full_shells.csv \
      --local full_local.nc --out monthly/
"""
import argparse, os, datetime as _dt
import numpy as np
import pandas as pd
import xarray as xr

KEY = ["cell", "datetime"]
FILL_F = np.float32(np.nan)

UNITS = {  # units / descriptions for the main derived variables (by prefix or exact name)
    "wv_": ("K", "6.7 um brightness temperature"),
    "wvbt_": ("K", "median clear-sky 6.7 um brightness temperature in ring"),
    "vza": ("degree", "view zenith angle of the 6.7 um pixels from the platform that supplied them"),
    "wv_vza": ("degree", "median view zenith angle of the footprint 6.7 um pixels"),
    "wv_platform": ("1", "platform supplying the 6.7 um pixels (GridSat satid_wv, nadir-most)"),
    "wv_platform_frac": ("1", "fraction of the pixels supplied by wv_platform"),
    "gs_area_km2": ("km2", "GridSat footprint area (IR < 245 K)"),
    "gs_ir_min": ("K", "minimum IR brightness temperature in GridSat footprint"),
    "gs_a_km": ("km", "footprint ellipse semi-major axis"),
    "gs_b_km": ("km", "footprint ellipse semi-minor axis"),
    "gs_orient_deg": ("degree", "long-axis orientation, clockwise from north (0-180)"),
    "vza_deg": ("degree", "satellite view zenith angle at the track point"),
    "core_offset_km": ("km", "distance from track point to coldest footprint pixel"),
    "motion_dir_deg": ("degree", "storm motion direction, clockwise from north"),
    "motion_speed_ms": ("m s-1", "storm motion speed from the track"),
    "nq_": ("1", "number of usable motion quarters (0-4) in shell"),
    "qmask_": ("1", "usable quarters as bits: 1 front_left, 2 front_right, 4 rear_left, 8 rear_right"),
}


def describe(name):
    if name.endswith("_vza") or name.startswith("vza_"):
        return {"units": "degree", "long_name": "view zenith angle of the 6.7 um pixels from their platform"}
    if "wv_platform_frac" in name:
        return {"units": "1", "long_name": "fraction of the 6.7 um pixels from the named platform"}
    if "wv_platform" in name:
        return {"long_name": "platform supplying the 6.7 um pixels (GridSat satid_wv, nadir-most)"}
    for k, (u, d) in UNITS.items():
        if name == k or (k.endswith("_") and name.startswith(k)):
            return {"units": u, "long_name": d}
    return {}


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


def build_month(month, obs, orig_cols, derived_cols, profiles, shells, local, attrs):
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
            ds[c].attrs.update(flag_values=np.array([-1, 0, 1, 2], np.int8),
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
                         ["npix", "n_clear", "wv_clear", "wv_platform", "wv_platform_frac", "vza",
                          "wv_allsky", "clear_frac", "cold_frac", "other_frac", "q_usable"], idx).items():
        ds[f"shell_{v}"] = da.reset_coords(drop=True).reindex(obs=ds.obs)
    # local evolution
    if local is not None:
        pts = pd.DataFrame({"cell": local.cell.values.astype(int),
                            "datetime": pd.to_datetime(local.t0.values), "pi": np.arange(local.sizes["point"])})
        m = pts.merge(idx, on=KEY, how="inner")
        if len(m):
            sub = (local.reset_coords(drop=True).isel(point=m.pi.values)
                   .assign_coords(point=m.obs.values).rename(point="obs"))
            for v in sub.data_vars:
                ds[f"local_{v}"] = sub[v].reindex(obs=ds.obs)
    for v in ds.data_vars:
        if v.startswith(("prof_", "shell_", "local_")):
            if v.endswith("wv_platform"):
                ds[v] = ds[v].fillna(b"").astype("S24") if ds[v].dtype.kind == "S" else \
                    ds[v].astype(object).where(ds[v].notnull(), "").astype("S24")
            else:
                ds[v] = ds[v].astype("float32")
            ds[v].attrs.update(describe(v.split("_", 1)[1]))
        if ds[v].dtype.kind == "f":
            enc[v] = {"zlib": True, "complevel": 4, "_FillValue": FILL_F if ds[v].dtype == np.float32 else np.nan}
        elif ds[v].dtype.kind in "iu":
            enc[v] = {"zlib": True, "complevel": 4, "_FillValue": None}   # keep integers as integers
        elif ds[v].dtype.kind == "S":
            enc[v] = {"zlib": True, "complevel": 4}
    ds.attrs.update(attrs)
    ds.attrs["month"] = month
    ds.attrs["n_obs"] = len(obs)
    return ds, enc


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--storms", required=True); p.add_argument("--along", required=True)
    p.add_argument("--profiles"); p.add_argument("--shape"); p.add_argument("--shells"); p.add_argument("--local")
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
    obs, orig_cols, derived = obs_frame(storms, along, shape)
    attrs = {
        "title": "Tracked convective storms with GridSat-B1 6.7 um water vapour sampling",
        "storm_source": os.path.basename(a.storms),
        "gridsat": "GridSat-B1 v02r01 (NOAA NCEI), irwin_cdr and irwvp",
        "humidity_note": "No UTH is stored. Clear-sky 6.7 um brightness temperatures are given with the "
                         "platform that supplied them (wv_platform*) and the view zenith angle (vza*), "
                         "so UTH can be computed offline with platform-specific coefficients.",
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
        ds, enc = build_month(str(month), grp, orig_cols, derived, profiles, shells, local, attrs)
        path = os.path.join(a.out, f"storms_gridsat_wv_{month}.nc")
        ds.to_netcdf(path, encoding=enc)
        print(f"{path}: {len(grp)} obs, {os.path.getsize(path) / 1e6:.1f} MB, {len(ds.data_vars)} variables")


if __name__ == "__main__":
    main()
