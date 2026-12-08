"""Track convective systems in GridSat-B1 IR with the ISCCP-H CT tobac settings.

Usage: python3 -I track_gridsat.py <gridsat_dir> <out_dir>
"""
import sys, glob, os, warnings
import numpy as np
import xarray as xr
import tobac

warnings.filterwarnings("ignore")
src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)

files = sorted(glob.glob(os.path.join(src, "GRIDSAT-B1.*.nc")))
bt = xr.concat(
    [xr.open_dataset(f)["irwin_cdr"].sel(lat=slice(-60, 60)).load() for f in files],
    dim="time",
)
bt = bt.fillna(300.0)  # treat missing scan lines as warm (no cloud)
bt.name = "bt"

dxy = 0.07 * 111.32e3   # m, at the equator
dt = 3 * 3600.0         # s

features = tobac.feature_detection_multithreshold(
    bt, dxy,
    threshold=[245, 220], target="minimum",
    n_min_threshold=2, position_threshold="weighted_diff",
    sigma_threshold=1.5, n_erosion_threshold=2,
)
print("features:", len(features))

mask, features = tobac.segmentation_2D(
    features, bt, dxy, threshold=245, target="minimum",
)

tracks = tobac.linking_trackpy(
    features, bt, dt=dt, dxy=dxy,
    v_max=30, method_linking="predict",
    adaptive_stop=2, adaptive_step=0.95,
    stubs=2, subnetwork_size=20,
)
tracks.to_csv(os.path.join(out, "tracks_19830123.csv"), index=False)
mask.to_netcdf(os.path.join(out, "mask_19830123.nc"))
print("tracked features:", (tracks.cell >= 0).sum(), "cells:", tracks.loc[tracks.cell >= 0, "cell"].nunique())
