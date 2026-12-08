"""Paper figure: GridSat-B1 sampling of a tracked storm (spatial + temporal)."""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import distance_transform_edt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import storm_wv_pipeline as P

CSV = "storms_19950915.csv"   # edit: storm CSV
GDIR = "gs95"   # edit: GridSat folder
CELL, T0 = 707077, pd.Timestamp("1995-09-15 03:00")
BOXES = [3, 5, 7, 9, 11]

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "font.family": "DejaVu Sans"})
storms = P.read_storms(CSV); files = P.gridsat_files(GDIR)
trk = storms[storms.cell == CELL].sort_values("datetime")
lat, lon, ir, wv, _ = P.load_gridsat(files[T0])
LAT, LON = np.meshgrid(lat, lon, indexing="ij")
s0 = storms[storms.datetime == T0].reset_index(drop=True)
lab = P.footprint_labels(s0, LAT, LON, ir)
k = int(np.flatnonzero(s0.cell.values == CELL)[0])
plat, plon = s0.latitude[k], s0.lon360[k]

# crop (a): +-9.5 deg lat
rows = np.flatnonzero(np.abs(lat - plat) <= 9.5)
dl = (lon - plon + 180) % 360 - 180
cols = np.flatnonzero(np.abs(dl) <= 9.5 / np.cos(np.deg2rad(plat)))
cols = cols[np.argsort(dl[cols])]
X = ((plon + dl[cols]) + 180) % 360 - 180
Y = lat[rows]
mine = lab[np.ix_(rows, cols)] == k
_, (iy, ix) = distance_transform_edt(~mine, return_indices=True)
SL, SO = np.meshgrid(Y, lon[cols], indexing="ij")
dist = P.gc_km(SL, SO, Y[iy], lon[cols][ix]); dist[mine] = 0
others = (lab[np.ix_(rows, cols)] >= 0) & ~mine

# core = coldest pixel in footprint
ii, jj = np.nonzero(mine)
m = np.argmin(ir[np.ix_(rows, cols)][ii, jj])
ci, cj = ii[m], jj[m]
pi = np.argmin(np.abs(Y - plat)); pj = np.argmin(np.abs(X - (((plon + 180) % 360) - 180)))

wvcm = LinearSegmentedColormap.from_list("wv", ["#ffffff", "#9ec9ff", "#2a5db0", "#202040", "#a06020", "#ffd060"])
fig = plt.figure(figsize=(7.2, 7.2))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.55], width_ratios=[1.12, 1], hspace=0.42, wspace=0.28,
                      left=0.08, right=0.98, top=0.975, bottom=0.1)

# ---------------- (a) footprint, rings, track
ax = fig.add_subplot(gs[0, 0])
im = ax.pcolormesh(X, Y, wv[np.ix_(rows, cols)], cmap=wvcm, vmin=205, vmax=255, shading="auto", rasterized=True)
ax.contour(X, Y, ir[np.ix_(rows, cols)], levels=[245], colors="0.45", linewidths=0.4)
ax.contourf(X, Y, others.astype(float), levels=[0.5, 1.5], colors="none", hatches=["...."])
ax.contour(X, Y, mine.astype(float), levels=[0.5], colors="#c0392b", linewidths=1.2)
styles = [("-", 1.1), ("--", 0.9), ("-.", 0.9), (":", 1.1)]
for (a, b), (ls, lw) in zip(P.RINGS_KM, styles):
    ax.contour(X, Y, dist, levels=[b], colors="k", linewidths=lw, linestyles=ls)
tx = ((trk.lon360 + 180) % 360) - 180
ax.plot(tx, trk.latitude, "-", color="#d4537e", lw=1.2, zorder=5)
ax.plot(tx, trk.latitude, "o", color="#d4537e", ms=3.5, mec="k", mew=0.4, zorder=6)
ax.plot(tx[trk.datetime == T0], trk.latitude[trk.datetime == T0], "o", color="#d4537e", ms=7, mec="k", mew=0.8, zorder=7)
zx0, zx1 = X[cj] - 0.95, X[cj] + 0.95; zy0, zy1 = Y[ci] - 0.95, Y[ci] + 0.95
ax.add_patch(Rectangle((zx0, zy0), zx1 - zx0, zy1 - zy0, fill=False, ec="k", lw=0.8))
ax.set_aspect(1 / np.cos(np.deg2rad(plat)))
ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
ax.text(0.02, 0.98, "(a)", transform=ax.transAxes, va="top", fontweight="bold",
        bbox=dict(fc="w", ec="none", pad=1))
cb = fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.13, fraction=0.05, aspect=35, extend="both")
cb.set_label("6.7 µm brightness temperature (K)")
handles = [Line2D([], [], color="#c0392b", lw=1.2, label="Storm footprint (IR < 245 K)"),
           Patch(fc="none", ec="0.3", hatch="....", lw=0, label="Other storms"),
           Line2D([], [], color="#d4537e", marker="o", ms=3.5, mec="k", mew=0.4, label="Track (t0 enlarged)")]
handles += [Line2D([], [], color="k", ls=ls, lw=lw, label=f"{a}–{b} km ring")
            for (a, b), (ls, lw) in zip(P.RINGS_KM, styles)]
ax.set_xticks(np.arange(-10, 6, 5))
axa_handles = handles

# ---------------- (b) pixel-scale boxes
ax = fig.add_subplot(gs[0, 1])
h = 13
r_ = np.arange(ci - h, ci + h + 1); c_ = np.arange(cj - h, cj + h + 1)
sub_ir = ir[np.ix_(rows, cols)][np.ix_(r_, c_)]
sub_mine = mine[np.ix_(r_, c_)]
ax.imshow(sub_ir, origin="lower", cmap="Greys", vmin=200, vmax=290, extent=[-h - .5, h + .5, -h - .5, h + .5])
ax.contour(np.arange(-h, h + 1), np.arange(-h, h + 1), sub_mine.astype(float), levels=[0.5], colors="#c0392b", linewidths=1.0)
for g in np.arange(-h - .5, h + 1):
    ax.axhline(g, color="0.8", lw=0.2); ax.axvline(g, color="0.8", lw=0.2)
oc = ["#7f1d1d", "#b91c1c", "#d85a30", "#ef9f27", "#f5c518"]
for n, c in zip(BOXES, oc):
    q = n / 2
    ax.add_patch(Rectangle((-q, -q), n, n, fill=False, ec=c, lw=1.2))
pr, pc = pi - ci, pj - cj
for n in BOXES:
    q = n / 2
    ax.add_patch(Rectangle((pc - q, pr - q), n, n, fill=False, ec="#d4537e", lw=0.6, ls="--"))
ax.plot(0, 0, "s", color=oc[0], ms=4); ax.plot(pc, pr, "o", color="#d4537e", ms=5, mec="k", mew=0.5)
ax.set_xlim(-h - .5, h + .5); ax.set_ylim(-h - .5, h + .5)
ticks = np.arange(-12, 13, 4)
ax.set_xticks(ticks); ax.set_yticks(ticks)
ax.set_xlabel("Pixels from core (0.07° ≈ 7.8 km)"); ax.set_ylabel("Pixels from core")
ax.text(0.02, 0.98, "(b)", transform=ax.transAxes, va="top", fontweight="bold", bbox=dict(fc="w", ec="none", pad=1))
fig.legend(handles=axa_handles, loc="upper center", bbox_to_anchor=(0.76, ax.get_position().y0 - 0.075),
           ncol=2, fontsize=6.5, frameon=False, handlelength=2.0, labelspacing=0.35, columnspacing=1.0,
           title="Panel (a)", title_fontsize=6.5)
hb = [Line2D([], [], color=c, lw=1.2, label=f"{n}×{n} ({n * 7.8:.0f} km)") for n, c in zip(BOXES, oc)]
hb += [Line2D([], [], color="#d4537e", lw=0.6, ls="--", label="Same, at track point")]
ax.legend(handles=hb, loc="lower right", fontsize=6, frameon=True, framealpha=0.9, title="Core boxes", title_fontsize=6,
          labelspacing=0.25, handlelength=1.6)

# ---------------- (c) temporal sampling
ax = fig.add_subplot(gs[1, :])
npts = 6; dts = np.arange(-24, 49, 3)
for r in range(npts):
    for d in dts:
        k_ = d // 3
        present = -r <= k_ <= (npts - 1 - r)
        anchor = d == 0
        fc = "#9fe1cb" if anchor else ("#f5c4b3" if present else "#ece9e1")
        ax.add_patch(Rectangle((d - 1.35, r - 0.38), 2.7, 0.76, fc=fc, ec="#0f6e56" if anchor else "0.6",
                               lw=1.0 if anchor else 0.3))
ax.set_xlim(-26, 50); ax.set_ylim(npts - 0.4, -0.6)
ax.set_yticks(range(npts)); ax.set_yticklabels([f"τ{r + 1}" for r in range(npts)])
ax.set_xticks(np.arange(-24, 49, 12))
ax.set_xlabel("Time from track point, Δt (h)"); ax.set_ylabel("Track point (3-hourly)")
for s in ["top", "right"]:
    ax.spines[s].set_visible(False)
ax.text(-0.055, 1.02, "(c)", transform=ax.transAxes, va="bottom", fontweight="bold")
hc = [Patch(fc="#9fe1cb", ec="#0f6e56", label="Δt = 0: along-track sample"),
      Patch(fc="#f5c4b3", ec="0.6", lw=0.3, label="Storm over the fixed zones"),
      Patch(fc="#ece9e1", ec="0.6", lw=0.3, label="Before / after: local evolution")]
ax.legend(handles=hc, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3, fontsize=7, frameon=False,
          handlelength=1.4, columnspacing=1.5)

fig.savefig("fig_gridsat_sampling.png", dpi=300)
fig.savefig("fig_gridsat_sampling.pdf")
print("core", Y[ci], X[cj], "pt offset px", pr, pc)
