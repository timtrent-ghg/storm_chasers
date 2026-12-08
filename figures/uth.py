"""Clear-sky upper-tropospheric humidity (UTH) from GridSat-B1 6.7 um brightness temperature.

UTH (% w.r.t. liquid water) = cos(vza) * exp(a + b * Tb_6.7)
a = 31.50, b = -0.115 K^-1 (HIRS-type 6.7 um, nadir; Soden & Bretherton 1993 form,
coefficients as tabulated in Lang et al. 2020). GridSat-B1 WV is HIRS inter-calibrated.
Clear sky: IR window BT >= 260 K everywhere in a 5x5-pixel window.

Usage: python3 -I uth.py <gridsat_dir> <out_dir>
"""
import sys, os, glob
import numpy as np
import xarray as xr
from scipy.ndimage import minimum_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

A, B = 31.50, -0.115
R_E, H_SAT = 6371.0, 35786.0
src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
box = dict(lat=slice(-40, 40), lon=slice(-75, 75))


def vza(lat, lon, sublon):
    """Satellite viewing zenith angle (rad) for a geostationary satellite at sublon."""
    la, lo = np.deg2rad(lat)[:, None], np.deg2rad(lon - sublon)[None, :]
    cosg = np.cos(la) * np.cos(lo)                     # cos of Earth-central angle
    r = R_E + H_SAT
    d = np.sqrt(R_E**2 + r**2 - 2 * R_E * r * cosg)   # slant range
    return np.arccos(np.clip((r * cosg - R_E) / d, -1, 1))


fields = []
for f in sorted(glob.glob(os.path.join(src, "GRIDSAT-B1.*.nc"))):
    ds = xr.open_dataset(f).squeeze().sel(**box)
    ir, wv = ds.irwin_cdr.values, ds.irwvp.values
    clear = minimum_filter(np.nan_to_num(ir, nan=0), size=5) >= 260
    mu = np.cos(vza(ds.lat.values, ds.lon.values, 0.0))  # Meteosat-2 at 0 deg
    uth = np.where(clear & np.isfinite(wv), mu * np.exp(A + B * wv), np.nan)
    fields.append(xr.DataArray(uth, coords=dict(lat=ds.lat, lon=ds.lon), dims=("lat", "lon"))
                  .expand_dims(time=[ds.time.values]))

uth = xr.concat(fields, "time").rename("uth")
uth.attrs.update(units="%", long_name="Clear-sky upper-tropospheric humidity w.r.t. liquid water")
uth.to_netcdf(f"{out}/uth_19830123.nc")

snap = uth.sel(time="1983-01-23T12").squeeze()
mean = uth.mean("time")
n = uth.notnull().sum("time")
print("12 UTC: clear fraction %.2f, median %.1f %%, p5-p95 %.1f-%.1f %%, >100%%: %.2f %%"
      % (float(snap.notnull().mean()), float(snap.median()),
         *np.nanpercentile(snap, [5, 95]), float((snap > 100).sum() / snap.notnull().sum() * 100)))

fig, axs = plt.subplots(2, 1, figsize=(6, 9), constrained_layout=True)
ext = [float(uth.lon[0]), float(uth.lon[-1]), float(uth.lat[0]), float(uth.lat[-1])]
for ax, fld, title in [(axs[0], snap, "Clear-sky UTH, 12 UTC"),
                       (axs[1], mean.where(n >= 3), "Clear-sky UTH, daily mean (≥3 of 8 clear)")]:
    ax.set_facecolor("0.75")
    im = ax.imshow(fld, origin="lower", extent=ext, cmap="BrBG", vmin=0, vmax=80, interpolation="nearest")
    ax.set_title(f"{title}\n23 Jan 1983, Meteosat-2 view", fontsize=11)
    ax.set_xticks(range(-75, 76, 25)); ax.set_yticks(range(-40, 41, 20)); ax.tick_params(labelsize=8)
cb = fig.colorbar(im, ax=axs, orientation="horizontal", shrink=0.85, aspect=30, pad=0.02, extend="max")
cb.set_label("UTH (% w.r.t. liquid water); grey = cloudy / no WV data", fontsize=9)
fig.savefig(f"{out}/uth_19830123.png", dpi=150)
