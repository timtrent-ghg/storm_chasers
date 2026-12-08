"""Same-place, same-time-of-day control for the local 6.7 um evolution.

For every storm point (cell, t0) the zones frozen at t0 (footprint + distance rings,
exactly as in storm_wv_local.py) are sampled again over a window centred on a
control time t0c = t0 + n days, at the same place and the same time of day.
n is the first of CONTROL_DAYS whose whole -24..+48 h window lies inside the
available GridSat times; days -3 and -4 come first because their windows end
before the storm's own window starts.

Output: netCDF cube (point, dt_hours, zone) with the same variables as the
storm cube, plus `shift_days` per point.

Usage:
  python3 -I storm_wv_control.py <storms.csv> <gridsat_dir> <out.nc>
"""
import sys, os
import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import storm_wv_pipeline as P
import storm_wv_local as L

CONTROL_DAYS = [-3, -4, -5, 4, 5, 3]
VARS = [v for v in L.CUBE_VARS if v != "wv_platform"]


def main(csv, gdir, out):
    storms = P.read_storms(csv)
    files = P.gridsat_files(gdir)
    times = list(files)
    t_first, t_last = times[0], times[-1]
    targets = storms[storms.datetime.isin(times)]
    cache = L.GridCache(files, storms)
    max_km = L.RINGS_KM[-1][1]
    dts = np.arange(L.DT_MIN, L.DT_MAX + 1, 3)

    # pass 1: zones at each storm point's own time, and its control shift
    zones, meta = [], []
    for t0, grp in targets.groupby("datetime"):
        g0 = cache.get(t0)
        s0 = g0["s"]
        shift = next((n for n in CONTROL_DAYS
                      if t0 + pd.Timedelta(days=n, hours=L.DT_MIN) >= t_first
                      and t0 + pd.Timedelta(days=n, hours=L.DT_MAX) <= t_last), None)
        if shift is None:
            continue
        for cell in grp.cell.values:
            k = int(np.flatnonzero(s0.cell.values == cell)[0])
            z = L.zones_for_point(g0, k, max_km)
            if z is None:
                continue
            zones.append({n: v.astype(np.int32) for n, v in z.items()})
            meta.append((int(cell), t0, shift))
        print("zones", t0, len(grp), "shift", shift, flush=True)
    cache.cache.clear()

    npt = len(meta)
    arr = {v: np.full((npt, len(dts), len(L.ZONES)), np.nan, np.float32) for v in VARS}
    plat = np.full((npt, len(dts), len(L.ZONES)), "", dtype="S24")
    # which (point, dt) need each file time
    need = {}
    for i, (cell, t0, n) in enumerate(meta):
        t0c = t0 + pd.Timedelta(days=n)
        for j, d in enumerate(dts):
            t = t0c + pd.Timedelta(hours=float(d))
            if t in files:
                need.setdefault(t, []).append((i, j))

    # pass 2: one read per GridSat time
    for t in sorted(need):
        g = cache.get(t)
        for i, j in need[t]:
            cell = meta[i][0]
            for zi, name in enumerate(L.ZONES):
                r = L.zone_stats(g, zones[i][name], cell)
                for v in VARS:
                    arr[v][i, j, zi] = r[v]
                plat[i, j, zi] = r["wv_platform"]
        cache.cache.clear()                  # each time is needed once in this pass
        print("sampled", t, len(need[t]), flush=True)

    pts = [f"{c}_{t0:%Y%m%d%H}" for c, t0, _ in meta]
    arr["wv_platform"] = plat
    ds = xr.Dataset({v: (("point", "dt_hours", "zone"), a) for v, a in arr.items()},
                    coords=dict(point=pts, dt_hours=dts.astype(float), zone=L.ZONES,
                                cell=("point", [m[0] for m in meta]),
                                t0=("point", [m[1] for m in meta]),
                                shift_days=("point", np.array([m[2] for m in meta], np.int8))))
    ds.attrs["description"] = ("Control: zones fixed at each storm point's t0 geography, sampled "
                               "around t0 + shift_days at the same place and time of day")
    ds.to_netcdf(out, encoding={v: {"zlib": True, "complevel": 4} for v in arr})
    print("wrote", out, dict(ds.sizes))


if __name__ == "__main__":
    main(*sys.argv[1:4])
