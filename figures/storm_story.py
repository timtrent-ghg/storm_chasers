#!/usr/bin/env python3
"""Tell the story of one storm in one figure: birth, peak, death and the moist air it leaves.

Rows of the figure
  a-d  maps (only with --gridsat): clear-sky UTH (or 6.7 um BT) with cloud in grey,
       this storm's footprint in red, its track, and the fixed zone watched in f and g
       (the footprint at the anchor time and 100 km around it, dashed)
  e    life cycle: cold-cloud area against time from the anchor, with the map times
  f    the anchor place: UTH in the 0-100 km ring (and footprint) against the same
       place 3-5 days away (control), with the hours when the storm's cloud was overhead
  g    storm minus control for every zone: how far out and how long the anomaly lasts

The anchor is the storm's largest footprint by default (--anchor peak); 'birth' and
'death' use its first or last time. All times are hours from the anchor, as in the files.

Usage
  python3 figures/storm_story.py work_1995/monthly/storms_gridsat_wv_1995-09.nc --cell 702974 \
      --gridsat /data/gridsat_1995 --out story_702974.png
  python3 figures/storm_story.py work_1995/monthly/*.nc --cell 702974 --quantity bt    # no maps

Without --gridsat the figure has rows e-g only; those come from the monthly files alone.
Storms that cross a month boundary: pass both months' files.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))

ZONES = ["footprint", "0_100km", "100_200km", "200_400km", "400_800km"]
ZLAB = ["footprint", "0–100 km", "100–200 km", "200–400 km", "400–800 km"]
Q = {"uth": dict(local="local_uth_clear", ctrl="control_uth_clear", unit="%RH", name="UTH",
                 vmin=0, vmax=80, anom=40, moist_up=True,
                 cmap=["#8c510a", "#d8b365", "#f6e8c3", "#c7dcef", "#6baed6", "#08519c"]),
     "bt": dict(local="local_wv_clear", ctrl="control_wv_clear", unit="K", name="6.7 µm BT",
                vmin=230, vmax=255, anom=8, moist_up=False,
                cmap=["#08519c", "#6baed6", "#c7dcef", "#f6e8c3", "#d8b365", "#8c510a"])}
STORM = "#c0392b"      # this storm
CTRL = "#7f7f7f"       # control and context
CLOUD = "#b4b4b4"      # cloudy pixels on the maps
MOIST = "#2166ac"      # storm-place line


def style():
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left", "legend.frameon": False,
                         "savefig.dpi": 300, "savefig.bbox": "tight", "pdf.fonttype": 42})


# ----------------------------------------------------------------------------- data
def load_cell(files, cell):
    """All rows of one storm (dataset, sorted by time) and every row at its times
    (DataFrame, used to rebuild footprints on the maps)."""
    parts, other = [], []
    for f in files:
        d = xr.open_dataset(f)
        m = d.cell.values == cell
        if m.any():
            parts.append(d.isel(obs=np.flatnonzero(m)).load())
            times = set(pd.to_datetime(d.datetime.values[m]))
            k = np.flatnonzero(pd.to_datetime(d.datetime.values).isin(times))
            other.append(d[["cell", "datetime", "latitude", "longitude", "min_lat", "max_lat",
                            "min_lon", "max_lon", "pixel_count"]].isel(obs=k).to_dataframe())
    if not parts:
        sys.exit(f"cell {cell} is not in {', '.join(files)}")
    s = xr.concat(parts, "obs") if len(parts) > 1 else parts[0]
    s = s.isel(obs=np.argsort(s.datetime.values))
    allrows = pd.concat(other).drop_duplicates(["cell", "datetime"]).reset_index(drop=True)
    allrows["datetime"] = pd.to_datetime(allrows["datetime"])
    allrows["lon360"] = allrows["longitude"] % 360
    for c in ("min_lon", "max_lon"):
        allrows[c] = allrows[c] % 360
    return s, allrows


def anchor_index(s, how):
    if how == "birth":
        return 0
    if how == "death":
        return s.sizes["obs"] - 1
    return int(np.nanargmax(s.gs_area_km2.values))


def lonfmt(v):
    v = (v + 180) % 360 - 180
    return f"{abs(v):.0f}°{'E' if v >= 0 else 'W'}"


def txt(v):
    v = v.item() if hasattr(v, "item") else v
    return (v.decode() if isinstance(v, bytes) else str(v)).replace(" (nearest)", "")


# ----------------------------------------------------------------------------- maps
class Maps:
    """GridSat crops around the track, with this storm's footprint and the anchor zone."""

    def __init__(self, gdir, s, allrows, quantity, t0, pad=8.0):
        import storm_wv_pipeline as P
        self.P, self.q = P, quantity
        self.files = P.gridsat_files(gdir)
        lat, lon = s.centroid_lat.values, s.centroid_lon.values % 360
        self.lon0 = float(np.degrees(np.angle(np.exp(1j * np.radians(lon)).mean())) % 360)
        dl = (lon - self.lon0 + 180) % 360 - 180
        self.box = (np.nanmin(lat) - pad, np.nanmax(lat) + pad, np.nanmin(dl) - pad * 1.25,
                    np.nanmax(dl) + pad * 1.25)
        self.s, self.allrows, self.t0 = s, allrows, t0
        self.zone = None

    def field(self, t):
        if t not in self.files:
            return None
        P = self.P
        lat, lon, ir, wv, sublons = P.load_gridsat(self.files[t])
        rows = np.flatnonzero((lat >= self.box[0]) & (lat <= self.box[1]))
        dl = (lon - self.lon0 + 180) % 360 - 180
        cols = np.flatnonzero((dl >= self.box[2]) & (dl <= self.box[3]))
        cols = cols[np.argsort(dl[cols])]
        sub = np.ix_(rows, cols)
        clear = P.clear_mask(ir, wv)[sub]
        if self.q == "uth":
            sat, names, geo = P.load_wv_platform(self.files[t], lat, lon)
            val = P.uth_grid(wv[sub], sat[sub], names, geo, lat[rows], lon[cols])
        else:
            val = wv[sub]
        LAT, LON = np.meshgrid(lat, lon, indexing="ij")
        st = self.allrows[self.allrows.datetime == t].reset_index(drop=True)
        own = np.zeros(clear.shape, bool)
        if len(st):
            lab = P.footprint_labels(st, LAT, LON, ir)[sub]
            k = np.flatnonzero(st.cell.values == int(self.s.cell.values[0]))
            if len(k):
                own = lab == k[0]
        return dict(x=dl[cols], y=lat[rows], val=np.where(clear, val, np.nan),
                    cloud=~clear & np.isfinite(ir[sub]), own=own)

    def set_zone(self, f):
        """Fixed zone of panels f and g: anchor footprint and 100 km around it."""
        from scipy.ndimage import distance_transform_edt
        if f is None or not f["own"].any():
            return
        lat0 = np.mean(f["y"])
        dy = np.abs(np.diff(f["y"]).mean()) * 111.32
        dx = np.abs(np.diff(f["x"]).mean()) * 111.32 * np.cos(np.radians(lat0))
        self.zone = dict(x=f["x"], y=f["y"], own=f["own"],
                         dist=distance_transform_edt(~f["own"], sampling=(dy, dx)))


def draw_map(ax, M, f, t, letter, label, cmap, q):
    lat0 = np.mean(M.box[:2])
    ax.set_facecolor("white")
    if f is None:
        ax.text(0.5, 0.5, "no GridSat file", transform=ax.transAxes, ha="center", va="center",
                color=CTRL)
        im = None
    else:
        ax.pcolormesh(f["x"], f["y"], np.where(f["cloud"], 1.0, np.nan), cmap=LinearSegmentedColormap.from_list("c", [CLOUD, CLOUD]),
                      shading="auto", rasterized=True)
        im = ax.pcolormesh(f["x"], f["y"], f["val"], cmap=cmap, vmin=q["vmin"], vmax=q["vmax"],
                           shading="auto", rasterized=True)
        if f["own"].any():
            ax.contour(f["x"], f["y"], f["own"].astype(float), levels=[0.5], colors=STORM, linewidths=1.0)
    if M.zone is not None:
        z = M.zone
        ax.contour(z["x"], z["y"], z["dist"], levels=[100.0], colors="k", linewidths=0.8,
                   linestyles="dashed")
    s = M.s
    dl = (s.centroid_lon.values % 360 - M.lon0 + 180) % 360 - 180
    tt = pd.to_datetime(s.datetime.values)
    ax.plot(dl, s.centroid_lat.values, color="0.2", lw=0.8)
    past = tt <= t
    ax.plot(dl[past], s.centroid_lat.values[past], color="0.2", lw=1.6)
    if past.any() and t <= tt[-1]:
        i = np.flatnonzero(past)[-1]
        ax.plot(dl[i], s.centroid_lat.values[i], "o", ms=3.5, mfc=STORM, mec="white", mew=0.6)
    ax.set_xlim(M.box[2], M.box[3]); ax.set_ylim(M.box[0], M.box[1])
    ax.set_aspect(1 / np.cos(np.radians(lat0)))
    xt = ax.get_xticks()
    ax.set_xticks(xt[(xt >= M.box[2]) & (xt <= M.box[3])])
    ax.set_xticklabels([lonfmt(v + M.lon0) for v in ax.get_xticks()])
    ax.yaxis.set_major_formatter(lambda v, p: f"{v:.0f}°")
    ax.tick_params(length=2, pad=1)
    ax.set_title(f"{letter}  {label}", fontsize=8, fontweight="bold", loc="left")
    return im


# ----------------------------------------------------------------------------- figure
def story(s, allrows, quantity="uth", anchor="peak", gdir=None):
    q = Q[quantity]
    ia = anchor_index(s, anchor)
    tt = pd.to_datetime(s.datetime.values)
    t0 = tt[ia]
    h = (tt - t0) / pd.Timedelta(hours=1)
    cell = int(s.cell.values[0])
    sg = 1 if q["moist_up"] else -1

    L = s[q["local"]].isel(obs=ia).transpose("dt_hours", "zone").sel(zone=ZONES)
    C = s[q["ctrl"]].isel(obs=ia).transpose("dt_hours", "zone").sel(zone=ZONES)
    self_fp = s["local_self_frac"].isel(obs=ia).sel(zone="footprint").values
    dt = L.dt_hours.values
    shift = float(s.control_shift_days.values[ia]) if "control_shift_days" in s else np.nan

    maps = gdir is not None
    style()
    fig = plt.figure(figsize=(7.2, 8.4 if maps else 5.2), layout="constrained")
    hr = [2.3, 1.45, 2.25] if maps else [1.45, 2.25]
    rows = fig.subfigures(len(hr), 1, height_ratios=hr)
    for r in rows:
        r.get_layout_engine().set(h_pad=0.04, w_pad=0.02)
    cmap = LinearSegmentedColormap.from_list("q", q["cmap"])
    letters = iter("abcdefg")

    # ---- a-d: maps at birth, anchor, death and a day after death
    snap = []
    if maps:
        M = Maps(gdir, s, allrows, quantity, t0)
        t_after = min(tt[-1] + pd.Timedelta(hours=24), t0 + pd.Timedelta(hours=48))
        cand = [(tt[0], "Birth"), (t0, {"peak": "Peak", "birth": "Birth", "death": "Last seen"}[anchor]),
                (tt[-1], "Last seen"), (t_after, "Aftermath")]
        seen, snaps = set(), []
        for t, lab in cand:
            if t not in seen:
                seen.add(t); snaps.append((t, lab))
        fields = {t: M.field(t) for t, _ in snaps}
        M.set_zone(fields.get(t0))
        axs = rows[0].subplots(1, len(snaps), sharey=True)
        im = None
        for j, (t, lab) in enumerate(snaps):
            ax = axs[j]
            hh = (t - t0) / pd.Timedelta(hours=1)
            ltr = next(letters)
            im = draw_map(ax, M, fields[t], t, ltr, f"{lab}, {hh:+.0f} h" if hh else f"{lab}, 0 h", cmap, q) or im
            if j:
                ax.tick_params(labelleft=False)
            snap.append((hh, ltr))
        if im is not None:
            cb = rows[0].colorbar(im, ax=list(axs), fraction=0.025, pad=0.01, shrink=0.8)
            cb.set_label(f"clear-sky {q['name']} ({q['unit']})")
            if not q["moist_up"]:
                cb.ax.invert_yaxis()
        rows[0].supxlabel("Grey: cloud.  Red outline: the storm.  Dark line: its track.  "
                 "Dashed: the zone watched in f and g (anchor footprint + 100 km).",
                 fontsize=7, color="0.3", x=0.02, ha="left")
        rows = rows[1:]

    # ---- e: life cycle
    ax = rows[0].subplots()
    area = s.gs_area_km2.values / 1e3
    ax.fill_between(h, 0, area, color=STORM, alpha=0.15, lw=0)
    ax.plot(h, area, color=STORM, lw=1.4, marker="o", ms=2.5)
    for hh, ltr in snap:
        ax.axvline(hh, color="0.4", lw=0.6, ls=":")
        ax.text(hh + 0.8, 0.97, ltr, transform=ax.get_xaxis_transform(), ha="left", va="top",
                fontsize=7, fontweight="bold", color="0.3")
    k = int(np.nanargmin(s.gs_ir_min.values))
    ax.annotate(f"coldest top {s.gs_ir_min.values[k]:.0f} K", (h[k], area[k]),
                xytext=(6, 10), textcoords="offset points", fontsize=7, color="0.25",
                arrowprops=dict(arrowstyle="-", color="0.5", lw=0.6))
    ax.set_xlim(min(h[0], dt[0]) - 3, max(h[-1], dt[-1]) + 3)
    ax.set_ylim(0, np.nanmax(area) * 1.25)
    ax.set_ylabel("cold-cloud area\n(10³ km²)")
    ax.set_xlabel(f"hours from the {anchor} ({t0:%d %b %Y %H:%M} UTC)")
    ax.set_title(f"{next(letters)}  The storm lived {int(s.lifetime_hours.values[0])} h and "
                 f"peaked at {np.nanmax(area):.0f}×10³ km²", loc="left")

    # ---- f: the anchor place against its control
    ax, ax_g = rows[1].subplots(1, 2, width_ratios=[1, 1.1])
    over = self_fp > 0.05
    for i in np.flatnonzero(over):
        ax.axvspan(dt[i] - 1.5, dt[i] + 1.5, color=STORM, alpha=0.10, lw=0)
    ax.plot(dt, C.sel(zone="0_100km"), color=CTRL, lw=1.2, ls="--")
    ax.plot(dt, L.sel(zone="footprint"), color=MOIST, lw=0.8, alpha=0.5)
    ax.plot(dt, L.sel(zone="0_100km"), color=MOIST, lw=1.8, marker="o", ms=2.5)
    y0, y1 = ax.get_ylim()
    ax.set_ylim(y0, y1 + 0.18 * (y1 - y0))
    labs = []
    for ser, text, color in [(L.sel(zone="0_100km"), "0–100 km", MOIST),
                             (L.sel(zone="footprint"), "footprint", MOIST),
                             (C.sel(zone="0_100km"), f"control, {shift:+.0f} d" if np.isfinite(shift) else "control", CTRL)]:
        v = ser.values; j = np.flatnonzero(np.isfinite(v))
        if len(j):
            labs.append([v[j[-1]], text, color])
    y0, y1 = ax.get_ylim(); gap = 0.075 * (y1 - y0)
    labs.sort(key=lambda r: r[0])
    for i in range(1, len(labs)):
        labs[i][0] = max(labs[i][0], labs[i - 1][0] + gap)
    for y, text, color in labs:
        ax.text(dt[-1] + 2, y, text, color=color, fontsize=7, va="center")
    if over.any():
        ax.text(dt[np.flatnonzero(over)].mean(), 1.0, "storm cloud\noverhead", transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=7, color=STORM)
    ax.set_xlim(dt[0] - 2, dt[-1] + 2)
    ax.set_xticks(np.arange(dt[0], dt[-1] + 1, 12))
    ax.set_xlabel("hours from the anchor")
    ax.spines["right"].set_visible(False)
    ax.set_ylabel(f"clear-sky {q['name']} ({q['unit']})")
    if not q["moist_up"]:
        ax.invert_yaxis()
    l = L.sel(zone="0_100km").values; c = C.sel(zone="0_100km").values
    after = dt > 0
    if np.isfinite(l[after]).any():
        j = np.flatnonzero(after)[np.nanargmax(sg * l[after])]
        last = np.flatnonzero(np.isfinite(l) & np.isfinite(c))
        tail = (f"; at {dt[last[-1]]:+.0f} h {l[last[-1]]:.0f}{' K' if quantity == 'bt' else ' %'} here, {c[last[-1]]:.0f} in the control"
                if len(last) else "")
        verb = {"peak": "peaked", "birth": "was born", "death": "was last seen"}[anchor]
        u = " K" if quantity == "bt" else " %"
        tail = tail.replace("; ", "\n")
        ttl = f"Where it {verb} (0–100 km): {'most moist' if q['moist_up'] else 'coldest'} {l[j]:.0f}{u} at {dt[j]:+.0f} h{tail}"
    else:
        ttl = "Where the storm was at the anchor (no clear-sky values)"
    ax.set_title(f"{next(letters)}  " + ttl, loc="left", fontsize=8)

    # ---- g: anomaly by zone and time
    ax = ax_g
    A = (L - C).values.T
    ax.set_facecolor("0.93")
    im = ax.pcolormesh(np.r_[dt - 1.5, dt[-1] + 1.5], np.arange(len(ZONES) + 1), np.ma.masked_invalid(A),
                       cmap=LinearSegmentedColormap.from_list("a", q["cmap"]),
                       norm=TwoSlopeNorm(0, -q["anom"], q["anom"]), shading="flat")
    ax.set_yticks(np.arange(len(ZONES)) + 0.5, ZLAB)
    ax.invert_yaxis()
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xticks(np.arange(dt[0], dt[-1] + 1, 12))
    ax.set_xlabel("hours from the anchor")
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(left=False)
    cb = rows[1].colorbar(im, ax=ax, fraction=0.06, pad=0.02)
    cb.set_label(f"storm − control ({q['unit']})")
    ax.set_title(f"{next(letters)}  Storm minus control in every zone:\nhow far out and how long", loc="left", fontsize=8)

    plat = txt(s.wv_platform.values[ia])
    fig.suptitle(f"Storm {cell}: {tt[0]:%d %b} – {tt[-1]:%d %b %Y}, "
                 f"{abs(float(s.centroid_lat.values[ia])):.0f}°{'N' if s.centroid_lat.values[ia] >= 0 else 'S'} "
                 f"{lonfmt(float(s.centroid_lon.values[ia]))}, seen by {plat}",
                 x=0.01, ha="left", fontsize=10, fontweight="bold")
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("nc", nargs="+", help="monthly storms_gridsat_wv_YYYY-MM.nc file(s)")
    ap.add_argument("--cell", type=int, required=True, help="storm (cell) id")
    ap.add_argument("--gridsat", help="folder of GridSat-B1 files; adds the maps")
    ap.add_argument("--anchor", choices=["peak", "birth", "death"], default="peak")
    ap.add_argument("--quantity", choices=["uth", "bt"], default="uth")
    ap.add_argument("--out", help="output file (.png or .pdf); default story_<cell>.png")
    a = ap.parse_args()
    s, allrows = load_cell(a.nc, a.cell)
    fig = story(s, allrows, a.quantity, a.anchor, a.gridsat)
    out = a.out or f"story_{a.cell}{'_bt' if a.quantity == 'bt' else ''}.png"
    fig.savefig(out)
    print("wrote", out)


if __name__ == "__main__":
    main()
