"""Example false-colour products from one GridSat-B1 file (phone-friendly layout).

Usage: python3 -I false_colour.py <gridsat_file> <out_dir>
"""
import sys, os
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, LinearSegmentedColormap

f, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
ds = xr.open_dataset(f).squeeze()
stamp = str(ds.time.values)[:13].replace("T", " ") + " UTC"
box = dict(lat=slice(-40, 40), lon=slice(-75, 75))   # Meteosat-2 disk (has VIS + WV)
sub = ds.sel(**box)
ir = sub.irwin_cdr.values
wv = sub.irwvp.values
vis = sub.vschn.values
lon, lat = sub.lon.values, sub.lat.values
ext = [lon[0], lon[-1], lat[0], lat[-1]]


def base(title, figsize=(6, 4.6)):
    fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)
    ax.set_title(f"{title}\n{stamp}", fontsize=11)
    ax.set_xticks(range(-75, 76, 25)); ax.set_yticks(range(-40, 41, 20))
    ax.tick_params(labelsize=8)
    return fig, ax


def hbar(fig, im, ax, label, **kw):
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.85, aspect=30, pad=0.02, **kw)
    cb.set_label(label, fontsize=9); cb.ax.tick_params(labelsize=8)
    return cb


# 1. Enhanced IR: grey above 245 K, stepped colours through the convective range
bounds = [180, 195, 200, 205, 210, 215, 220, 225, 230, 235, 240, 245]
cols = ["#ffffff", "#ff00ff", "#c00000", "#ff4000", "#ff9000", "#ffe000",
        "#40c040", "#008060", "#00a0ff", "#0050ff", "#202080"]
grey = plt.cm.Greys(np.linspace(0.75, 0.05, 20))   # 245 K -> 320 K
cmap = ListedColormap(cols + [tuple(g) for g in grey])
gb = np.linspace(245, 320, 21)[1:]
norm = BoundaryNorm(bounds + list(gb), cmap.N)
fig, ax = base("Enhanced IR (11 µm)")
im = ax.imshow(ir, origin="lower", extent=ext, cmap=cmap, norm=norm, interpolation="nearest")
hbar(fig, im, ax, "Brightness temperature (K); colours below 245 K", ticks=[195, 205, 215, 220, 230, 245, 270, 300])
fig.savefig(f"{out}/1_enhanced_ir.png", dpi=150); plt.close(fig)

# 2. Water vapour imagery
wvcmap = LinearSegmentedColormap.from_list("wv", ["#ffffff", "#9ec9ff", "#2a5db0", "#202040", "#a06020", "#ffd060"])
fig, ax = base("Water vapour (6.7 µm)")
im = ax.imshow(wv, origin="lower", extent=ext, cmap=wvcmap, vmin=205, vmax=255)
hbar(fig, im, ax, "Brightness temperature (K): white/blue moist, brown dry")
fig.savefig(f"{out}/2_water_vapour.png", dpi=150); plt.close(fig)

# 3. WV minus IR: positive values flag overshooting tops
d = wv - ir
fig, ax = base("WV − IR difference (overshooting tops)")
ax.imshow(ir, origin="lower", extent=ext, cmap="Greys", vmin=190, vmax=300)
dm = np.where((d > -2) & (ir < 225), d, np.nan)
im = ax.imshow(dm, origin="lower", extent=ext, cmap="YlOrRd", vmin=-2, vmax=6, interpolation="nearest")
hbar(fig, im, ax, "BT(6.7) − BT(11) (K), shown where > −2 K and IR < 225 K")
fig.savefig(f"{out}/3_wv_minus_ir.png", dpi=150); plt.close(fig)

# 4. Visible + IR sandwich
fig, ax = base("Visible + IR sandwich")
ax.imshow(np.clip(vis, 0, 1) ** 0.7, origin="lower", extent=ext, cmap="gray", vmin=0, vmax=1)
irm = np.where(ir < 240, ir, np.nan)
im = ax.imshow(irm, origin="lower", extent=ext, cmap="turbo_r", vmin=190, vmax=240, alpha=0.55, interpolation="nearest")
hbar(fig, im, ax, "Cloud-top BT (K), coloured where < 240 K over visible texture")
fig.savefig(f"{out}/4_vis_ir_sandwich.png", dpi=150); plt.close(fig)

# 5. VIS / IR / WV as R / G / B
def scale(x, lo, hi):
    return np.clip((x - lo) / (hi - lo), 0, 1)
R = scale(np.nan_to_num(vis, nan=0), 0.0, 0.9) ** 0.8
G = scale(np.nan_to_num(ir, nan=300), 300, 200)
B = scale(np.nan_to_num(wv, nan=260), 250, 215) ** 1.3
rgb = np.dstack([R, G, B])
rgb[~np.isfinite(wv)] = 0.15   # outside the Meteosat WV disk
fig, ax = base("RGB composite: R = VIS, G = cold IR, B = moist WV")
ax.imshow(rgb, origin="lower", extent=ext, interpolation="nearest")
ax.text(0.01, -0.13, "White: thick high cloud   Red/orange: low cloud, desert   Cyan/blue: thin cirrus, moist upper air",
        transform=ax.transAxes, fontsize=8, va="top")
fig.savefig(f"{out}/5_rgb_vis_ir_wv.png", dpi=150); plt.close(fig)
print("done")
