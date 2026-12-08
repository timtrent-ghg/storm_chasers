"""Local (Eulerian) 6.7 um evolution around every along-track storm point.

For each storm row at time t0 (with a GridSat file), the storm's GridSat footprint
and rings at fixed distances from its edge are frozen in place. At every GridSat
time t in [t0 + DT_MIN, t0 + DT_MAX] the script records, per zone:
  wv_clear    median clear-sky 6.7 um BT (K)
  uth_clear   median clear-sky UTH (%, FIDUCEO method, wv_uth.py)
  wv_platform platform supplying most clear-sky 6.7 um pixels (GridSat satid_wv)
  wv_platform_frac  fraction of those pixels from that platform
  vza         median view zenith angle (deg) of those pixels from their platform
  wv_allsky   median all-sky 6.7 um BT (K)
  clear_frac  fraction of zone that is clear
  cold_frac   fraction of zone with IR < 245 K
  self_frac   fraction of zone covered by this storm's own footprint at t
  other_frac  fraction of zone covered by other tracked storms at t

Output: long CSV (one row per point x dt x zone) and a netCDF cube
(point, dt, zone).

Usage:
  python3 -I storm_wv_local.py <storms.csv> <gridsat_dir> <out_prefix> [cell ...]
"""
import sys, os
from collections import OrderedDict
import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import distance_transform_edt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import storm_wv_pipeline as P
import wv_uth

DT_MIN, DT_MAX = -24, 48            # hours
RINGS_KM = P.RINGS_KM
ZONES = ["footprint"] + [f"{a}_{b}km" for a, b in RINGS_KM]
RING_STRIDE = 2                     # subsample ring pixels (every 2nd row/col) for speed
CACHE_FILES = 26
CUBE_VARS = ["wv_clear", "uth_clear", "wv_platform", "wv_platform_frac", "vza", "wv_allsky",
             "clear_frac", "cold_frac", "self_frac", "other_frac"]


class GridCache:
    """Loads each GridSat time once: IR, WV, clear mask and storm labels."""

    def __init__(self, files, storms):
        self.files, self.storms, self.cache = files, storms, OrderedDict()

    def get(self, t):
        if t in self.cache:
            self.cache.move_to_end(t)
            return self.cache[t]
        lat, lon, ir, wv, sub = P.load_gridsat(self.files[t])
        LAT, LON = np.meshgrid(lat, lon, indexing="ij")
        s_t = self.storms[self.storms.datetime == t].reset_index(drop=True)
        label = P.footprint_labels(s_t, LAT, LON, ir) if len(s_t) else np.full(ir.shape, -1, np.int32)
        cell_of = np.append(s_t.cell.values, -1)                 # label -> cell id (-1 = none)
        cells = cell_of[label].astype(np.int32)                   # cell id per pixel
        sat, names, geo = P.load_wv_platform(self.files[t], lat, lon)
        sat[~np.isfinite(wv)] = -1
        clear = P.clear_mask(ir, wv, LAT, LON, sub)
        uth = np.where(clear, P.uth_grid(wv, sat, names, geo, lat, lon), np.nan).astype(np.float16)   # half precision: ~0.05 % relative, saves memory in the cache
        d = dict(lat=lat, lon=lon, ir=ir.ravel(), wv=wv.ravel(), uth=uth.ravel(),
                 clear=clear.ravel(), cells=cells.ravel(),
                 sat=sat.ravel(), names=names, geo=geo,
                 label=label, s=s_t, shape=ir.shape)
        self.cache[t] = d
        if len(self.cache) > CACHE_FILES:
            self.cache.popitem(last=False)
        return d


def zones_for_point(g, k, max_km):
    """Flat global indices of each zone for storm k (row in g['s']) at its own time."""
    lat, lon, label = g["lat"], g["lon"], g["label"]
    nlon = len(lon)
    clat, clon = g["s"].latitude[k], g["s"].lon360[k]
    half_lat = max_km / 111.32 + 3.0
    rows = np.flatnonzero(np.abs(lat - clat) <= half_lat)
    half_lon = half_lat / max(np.cos(np.deg2rad(min(abs(clat) + half_lat, 85))), 0.1)
    dlon = (lon - clon + 180) % 360 - 180
    cols = np.flatnonzero(np.abs(dlon) <= half_lon)
    cols = cols[np.argsort(dlon[cols])]
    mine = label[np.ix_(rows, cols)] == k
    if not mine.any():
        return None
    _, (iy, ix) = distance_transform_edt(~mine, return_indices=True)
    SL, SO = np.meshgrid(lat[rows], lon[cols], indexing="ij")
    dist = P.gc_km(SL, SO, lat[rows][iy], lon[cols][ix])
    flat = (rows[:, None] * nlon + cols[None, :])
    out = {"footprint": flat[mine]}
    sub = np.zeros_like(mine)
    sub[::RING_STRIDE, ::RING_STRIDE] = True
    for a, b in RINGS_KM:
        z = (~mine) & (dist > a) & (dist <= b) & sub
        out[f"{a}_{b}km"] = flat[z]
    return out


def zone_stats(g, idx, cell):
    if len(idx) == 0:
        return dict(wv_clear=np.nan, uth_clear=np.nan, wv_platform="", wv_platform_frac=np.nan, vza=np.nan, wv_allsky=np.nan,
                    clear_frac=np.nan, cold_frac=np.nan, self_frac=np.nan, other_frac=np.nan)
    w, ir, cl, c = g["wv"][idx], g["ir"][idx], g["clear"][idx], g["cells"][idx]
    wc = w[cl]
    ii = idx[cl]
    uc = g["uth"][ii].astype(np.float32)
    uc = uc[np.isfinite(uc)]
    nl = len(g["lon"])
    nm, fr, vz = P.platform_summary(g["sat"][ii], g["lat"][ii // nl], g["lon"][ii % nl], g["names"], g["geo"])
    return dict(
        wv_clear=float(np.median(wc)) if len(wc) else np.nan,
        uth_clear=float(np.median(uc)) if len(uc) else np.nan,
        wv_platform=nm, wv_platform_frac=fr, vza=vz,
        wv_allsky=float(np.nanmedian(w)) if np.isfinite(w).any() else np.nan,
        clear_frac=float(cl.mean()),
        cold_frac=float(np.nanmean(ir < P.COLD)),
        self_frac=float(np.mean(c == cell)),
        other_frac=float(np.mean((c >= 0) & (c != cell))),
    )


def main(csv, gdir, prefix, cells=None):
    storms = P.read_storms(csv)
    files = P.gridsat_files(gdir)
    times = list(files)
    if cells:
        targets = storms[storms.cell.isin([int(c) for c in cells])]
    else:
        targets = storms
    targets = targets[targets.datetime.isin(times)]
    cache = GridCache(files, storms)
    max_km = RINGS_KM[-1][1]
    recs = []
    for t0, grp in targets.groupby("datetime"):
        g0 = cache.get(t0)
        s0 = g0["s"]
        pts = []
        for cell in grp.cell.values:
            k = int(np.flatnonzero(s0.cell.values == cell)[0])
            z = zones_for_point(g0, k, max_km)
            if z is not None:
                pts.append((cell, z))
        window = [t for t in times if DT_MIN <= (t - t0) / pd.Timedelta(hours=1) <= DT_MAX]
        for t in window:
            g = cache.get(t)
            dt = (t - t0) / pd.Timedelta(hours=1)
            for cell, z in pts:
                for name in ZONES:
                    r = zone_stats(g, z[name], cell)
                    r.update(cell=int(cell), t0=t0, dt_hours=dt, time=t, zone=name, npix=len(z[name]))
                    recs.append(r)
        print(t0, len(pts), "points,", len(window), "times")
    df = pd.DataFrame(recs)
    cols = ["cell", "t0", "dt_hours", "time", "zone", "npix", "wv_clear", "uth_clear", "wv_platform", "wv_platform_frac",
            "vza", "wv_allsky", "clear_frac", "cold_frac", "self_frac", "other_frac"]
    df = df[cols].sort_values(["cell", "t0", "zone", "dt_hours"])
    df.to_csv(f"{prefix}.csv", index=False)

    # netCDF cube: point x dt x zone
    df["point"] = df.cell.astype(str) + "_" + df.t0.dt.strftime("%Y%m%d%H")
    dts = np.arange(DT_MIN, DT_MAX + 1, 3, dtype=float)
    cube = (df.set_index(["point", "dt_hours", "zone"])
              [CUBE_VARS].to_xarray().reindex(dt_hours=dts, zone=ZONES))
    cube["wv_platform"] = cube.wv_platform.fillna("").astype("S24")
    meta = df.drop_duplicates("point").set_index("point")[["cell", "t0"]].to_xarray()
    cube = cube.assign_coords(cell=meta.cell, t0=meta.t0)
    cube.wv_clear.attrs.update(units="K", long_name="median clear-sky 6.7 um BT")
    cube.uth_clear.attrs.update(units="%", long_name="median clear-sky UTH", method=wv_uth.describe())
    cube.wv_platform.attrs.update(long_name="platform supplying most clear-sky 6.7 um pixels (GridSat satid_wv)")
    cube.vza.attrs.update(units="degree", long_name="median view zenith angle of the clear-sky 6.7 um pixels")
    cube.attrs.update(description="Eulerian 6.7 um evolution in zones fixed at each storm point's t0 geography")
    cube.to_netcdf(f"{prefix}.nc", encoding={v: {"zlib": True, "complevel": 4} for v in CUBE_VARS})
    print("wrote", f"{prefix}.csv", len(df), "rows and", f"{prefix}.nc", dict(cube.sizes))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:] or None)
