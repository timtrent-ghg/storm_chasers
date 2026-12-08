"""Global map of clear-sky daily-mean UTH from GridSat-B1 (missing where no WV data)."""
import sys, os, glob
import numpy as np, xarray as xr
from scipy.ndimage import minimum_filter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
A, B, R_E, H = 31.50, -0.115, 6371.0, 35786.0
src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)

def mu(lat, lon, sublon):
    la, lo = np.deg2rad(lat)[:, None], np.deg2rad(lon - sublon)[None, :]
    c = np.cos(la) * np.cos(lo); r = R_E + H
    d = np.sqrt(R_E**2 + r**2 - 2 * R_E * r * c)
    return np.clip((r * c - R_E) / d, 0, 1)

acc = cnt = None
for f in sorted(glob.glob(os.path.join(src, "GRIDSAT-B1.*.nc"))):
    ds = xr.open_dataset(f).squeeze()
    ir, wv = ds.irwin_cdr.values, ds.irwvp.values
    clear = minimum_filter(np.nan_to_num(ir, nan=0), size=5) >= 260
    u = np.where(clear & np.isfinite(wv), mu(ds.lat.values, ds.lon.values, 0.0) * np.exp(A + B * wv), np.nan)
    acc = np.nan_to_num(u) if acc is None else acc + np.nan_to_num(u)
    cnt = np.isfinite(u).astype(int) if cnt is None else cnt + np.isfinite(u)
    lat, lon = ds.lat.values, ds.lon.values
mean = np.where(cnt >= 3, acc / np.maximum(cnt, 1), np.nan)
xr.DataArray(mean, coords=dict(lat=lat, lon=lon), dims=("lat", "lon"), name="uth_daily_mean",
             attrs=dict(units="%")).to_netcdf(f"{out}/uth_global_daily_mean_19830123.nc")

fig, ax = plt.subplots(figsize=(7, 4.6), constrained_layout=True)
ax.set_facecolor("0.8")
im = ax.imshow(mean[::2, ::2], origin="lower", extent=[lon[0], lon[-1], lat[0], lat[-1]],
               cmap="BrBG", vmin=0, vmax=80, interpolation="nearest")
ax.set_title("Clear-sky UTH, daily mean, 23 Jan 1983\n(GridSat-B1; grey = no water-vapour data or cloudy)", fontsize=10)
ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-60, 61, 30)); ax.tick_params(labelsize=8)
ax.set_xlabel("Longitude (°E)", fontsize=9); ax.set_ylabel("Latitude (°N)", fontsize=9)
cb = fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.85, aspect=30, pad=0.02, extend="max")
cb.set_label("UTH (% w.r.t. liquid water); ≥3 of 8 time steps clear", fontsize=9); cb.ax.tick_params(labelsize=8)
fig.savefig(f"{out}/uth_global_daily_mean_19830123.png", dpi=150)
print("valid fraction of 70S-70N:", round(float(np.isfinite(mean).mean()), 3))
