"""6.7 um water vapour evolution before and after one storm snapshot.

Takes the storm's footprint at a reference time t0 and holds that geography fixed
(Eulerian). At every available GridSat time it reports, for the t0 footprint and
for rings at fixed distances from the t0 storm edge:
  - clear-sky 6.7 um BT (median, K) and clear fraction
  - all-sky 6.7 um BT (median, K) and fraction of cold (< 245 K) cloud
It also records where the storm itself is at each time while it exists.

Usage:
  python3 -I storm_wv_timeseries.py <storms.csv> <gridsat_dir> <cell> <t0 "YYYY-mm-dd HH:MM"> <out_prefix>
"""
import sys, os, glob, re
import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt, minimum_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import storm_wv_pipeline as P

RINGS_KM = [(0, 100), (100, 200), (200, 400), (400, 800)]
HALF_BOX = 12.0   # deg latitude around the storm


def gridsat_files(gdir):
    out = {}
    for f in glob.glob(os.path.join(gdir, "GRIDSAT-B1*.nc")):
        m = re.search(r"(\d{4})[._](\d{2})[._](\d{2})[._](\d{2})", os.path.basename(f))
        if m:
            out[pd.Timestamp(f"{m[1]}-{m[2]}-{m[3]} {m[4]}:00")] = f
    return dict(sorted(out.items()))


def crop_index(lat, lon, clat, clon):
    """Row and column index arrays for a box around (clat, clon), lon in 0-360."""
    rows = np.flatnonzero(np.abs(lat - clat) <= HALF_BOX)
    half_lon = HALF_BOX / max(np.cos(np.deg2rad(clat)), 0.3)
    dlon = (lon - clon + 180) % 360 - 180
    cols = np.flatnonzero(np.abs(dlon) <= half_lon)
    cols = cols[np.argsort(dlon[cols])]           # contiguous across 0/360
    return rows, cols


def main(csv, gdir, cell, t0, prefix):
    storms = pd.read_csv(csv, low_memory=False)
    storms["datetime"] = pd.to_datetime(storms["datetime"])
    storms["lon360"] = storms["longitude"] % 360
    t0 = pd.Timestamp(t0)
    cell = int(cell)
    files = gridsat_files(gdir)
    if t0 not in files:
        raise SystemExit(f"No GridSat file for {t0}")

    # --- footprint of the chosen storm at t0
    s_t0 = storms[storms.datetime == t0].reset_index(drop=True)
    k = s_t0.index[s_t0.cell == cell]
    if len(k) == 0:
        raise SystemExit(f"Cell {cell} not present at {t0}")
    k = int(k[0])
    lat, lon, ir, wv, sub = P.load_gridsat(files[t0])
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    label = P.footprint_labels(s_t0, LAT, LON, ir)
    clat, clon = s_t0.latitude[k], s_t0.lon360[k]
    rows, cols = crop_index(lat, lon, clat, clon)
    sub_lat, sub_lon = lat[rows], lon[cols]
    mine = label[np.ix_(rows, cols)] == k
    if not mine.any():
        raise SystemExit("Storm has no GridSat footprint at t0")
    _, (iy, ix) = distance_transform_edt(~mine, return_indices=True)
    SL, SO = np.meshgrid(sub_lat, sub_lon, indexing="ij")
    dist = P.gc_km(SL, SO, sub_lat[iy], sub_lon[ix])
    dist[mine] = 0.0
    zones = {"footprint": mine}
    for a, b in RINGS_KM:
        zones[f"{a}_{b}km"] = (~mine) & (dist > a) & (dist <= b)

    # --- every available time
    track = storms[storms.cell == cell].set_index("datetime")
    recs = []
    for t, f in files.items():
        la, lo, irt, wvt, _ = P.load_gridsat(f)
        irc, wvc = irt[np.ix_(rows, cols)], wvt[np.ix_(rows, cols)]
        clear = minimum_filter(np.nan_to_num(irt, nan=0.0), size=5)[np.ix_(rows, cols)] >= P.CLEAR
        r = {"datetime": t, "dt_hours": (t - t0) / pd.Timedelta(hours=1),
             "storm_present": t in track.index}
        if r["storm_present"]:
            row = track.loc[t]
            r.update(storm_lat=row.latitude, storm_lon=row.longitude, storm_minTB=row.minTB_feature,
                     storm_dist_km=float(P.gc_km(clat, clon, row.latitude, row.longitude % 360)))
        for name, z in zones.items():
            w_all, w_clr = wvc[z], wvc[z & clear]
            r[f"{name}_wv_allsky"] = float(np.nanmedian(w_all)) if np.isfinite(w_all).any() else np.nan
            r[f"{name}_wv_clear"] = float(np.nanmedian(w_clr)) if np.isfinite(w_clr).any() else np.nan
            r[f"{name}_clear_frac"] = float(clear[z].mean())
            r[f"{name}_cold_frac"] = float(np.nanmean(irc[z] < P.COLD))
        recs.append(r)
    ts = pd.DataFrame(recs)
    ts.to_csv(f"{prefix}.csv", index=False)

    # --- plot (phone layout)
    fig, axs = plt.subplots(3, 1, figsize=(6, 10), sharex=True, constrained_layout=True)
    colours = plt.cm.viridis(np.linspace(0, 0.9, len(zones)))
    for (name, _), c in zip(zones.items(), colours):
        axs[0].plot(ts.dt_hours, ts[f"{name}_wv_allsky"], "o-", color=c, label=name.replace("_", "–", 1))
        if name != "footprint":
            axs[1].plot(ts.dt_hours, ts[f"{name}_wv_clear"], "o-", color=c, label=name.replace("_", "–", 1))
        axs[2].plot(ts.dt_hours, ts[f"{name}_cold_frac"], "o-", color=c)
    axs[0].set_ylabel("All-sky 6.7 µm BT (K)", fontsize=9)
    axs[1].set_ylabel("Clear-sky 6.7 µm BT (K)", fontsize=9)
    axs[2].set_ylabel("Cold-cloud (<245 K) fraction", fontsize=9)
    axs[2].set_xlabel("Hours from reference time", fontsize=9)
    axs[0].legend(fontsize=8, ncol=2, title="Fixed zone (t0 geography)", title_fontsize=8)
    for ax in axs:
        ax.axvline(0, color="k", lw=0.8, ls="--")
        ax.grid(alpha=0.3); ax.tick_params(labelsize=8)
        present = ts.dt_hours[ts.storm_present]
        if len(present):
            ax.axvspan(present.min(), present.max(), color="0.9", zorder=0)
    axs[0].set_title(f"Storm {cell}, t0 = {t0:%Y-%m-%d %H} UTC\n"
                     f"({clat:.1f}°N, {(clon + 180) % 360 - 180:.1f}°E); grey = storm tracked", fontsize=10)
    fig.savefig(f"{prefix}.png", dpi=150)
    print(ts[["datetime", "storm_present", "footprint_wv_allsky", "0_100km_wv_clear", "400_800km_wv_clear"]].round(1))


if __name__ == "__main__":
    main(*sys.argv[1:6])
