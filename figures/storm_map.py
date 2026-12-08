"""Map panels of one storm's evolution: 6.7 um BT, cold cloud, footprint, t0 rings, track.
Usage: python3 -I storm_map.py <storms.csv> <gridsat_dir> <cell> <t0> <out.png>"""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import distance_transform_edt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import storm_wv_pipeline as P

csv, gdir, cell, t0, out = sys.argv[1:6]
cell, t0 = int(cell), pd.Timestamp(t0)
storms = P.read_storms(csv); files = P.gridsat_files(gdir)
trk = storms[storms.cell == cell].sort_values("datetime")
clat, clon = trk.set_index("datetime").loc[t0, ["latitude", "lon360"]]
HL = 9.0
cm = LinearSegmentedColormap.from_list("wv", ["#ffffff", "#9ec9ff", "#2a5db0", "#202040", "#a06020", "#ffd060"])

def crop(lat, lon):
    rows = np.flatnonzero(np.abs(lat - clat) <= HL)
    dl = (lon - clon + 180) % 360 - 180
    cols = np.flatnonzero(np.abs(dl) <= HL / np.cos(np.deg2rad(clat)))
    cols = cols[np.argsort(dl[cols])]
    return rows, cols, clon + dl[cols]

# t0 footprint and ring distances (fixed geography)
lat, lon, ir, wv, _ = P.load_gridsat(files[t0])
LAT, LON = np.meshgrid(lat, lon, indexing="ij")
s0 = storms[storms.datetime == t0].reset_index(drop=True)
lab0 = P.footprint_labels(s0, LAT, LON, ir)
k0 = int(np.flatnonzero(s0.cell.values == cell)[0])
rows, cols, xlon = crop(lat, lon)
mine0 = lab0[np.ix_(rows, cols)] == k0
_, (iy, ix) = distance_transform_edt(~mine0, return_indices=True)
SL, SO = np.meshgrid(lat[rows], lon[cols], indexing="ij")
dist0 = P.gc_km(SL, SO, lat[rows][iy], lon[cols][ix]); dist0[mine0] = 0
X = np.where(xlon > 180, xlon - 360, xlon)

times = list(files)
fig, axs = plt.subplots(4, 2, figsize=(6.5, 12.5), constrained_layout=True)
for ax, t in zip(axs.flat, times):
    la, lo, irt, wvt, _ = P.load_gridsat(files[t])
    st = storms[storms.datetime == t].reset_index(drop=True)
    labt = P.footprint_labels(st, *np.meshgrid(la, lo, indexing="ij"), irt)
    w, i_ = wvt[np.ix_(rows, cols)], irt[np.ix_(rows, cols)]
    im = ax.pcolormesh(X, la[rows], w, cmap=cm, vmin=205, vmax=255, shading="auto", rasterized=True)
    ax.contour(X, la[rows], i_, levels=[245], colors="0.35", linewidths=0.4)
    kk = np.flatnonzero(st.cell.values == cell)
    if len(kk):
        ax.contourf(X, la[rows], (labt[np.ix_(rows, cols)] == kk[0]).astype(float), levels=[0.5, 1.5], colors="none", hatches=["////"])
        ax.contour(X, la[rows], (labt[np.ix_(rows, cols)] == kk[0]).astype(float), levels=[0.5], colors="red", linewidths=1.2)
    ax.contour(X, la[rows], dist0, levels=[100, 200, 400], colors="k", linewidths=0.7, linestyles=["-", "--", ":"])
    ax.contour(X, la[rows], mine0.astype(float), levels=[0.5], colors="k", linewidths=1.0)
    tx = np.where(trk.lon360 > 180, trk.lon360 - 360, trk.lon360)
    ax.plot(tx, trk.latitude, "-", color="magenta", lw=1)
    now = trk[trk.datetime == t]
    if len(now):
        nx = now.lon360.values[0]; nx = nx - 360 if nx > 180 else nx
        ax.plot(nx, now.latitude.values[0], "o", color="magenta", mec="k", ms=6)
    dt = (t - t0) / pd.Timedelta(hours=1)
    ax.set_title(f"{t:%d %b %H} UTC  ({dt:+.0f} h){'' if len(now) else '  – not tracked'}", fontsize=9)
    ax.set_aspect(1 / np.cos(np.deg2rad(clat))); ax.tick_params(labelsize=7)
for ax in axs.flat[len(times):]:
    ax.axis("off")
    ax.text(0.02, 0.95, "Red/hatched: storm footprint now\nBlack solid: footprint at t0\nBlack lines: 100 / 200 / 400 km\n  from t0 edge (fixed)\nGrey: 245 K IR edge\nMagenta: track, dot = now",
            transform=ax.transAxes, va="top", fontsize=8)
fig.suptitle(f"Storm {cell}: 6.7 µm BT, t0 = {t0:%d %b %Y %H} UTC", fontsize=11)
cb = fig.colorbar(im, ax=axs, orientation="horizontal", shrink=0.85, aspect=30, pad=0.01, extend="both")
cb.set_label("6.7 µm BT (K): white/blue moist, brown dry", fontsize=9); cb.ax.tick_params(labelsize=8)
fig.savefig(out, dpi=150)
