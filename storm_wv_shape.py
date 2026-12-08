"""Shape-aware GridSat sampling of tracked storms.

For each storm row with a GridSat footprint:
  * shape metrics from the GridSat footprint (km): moment ellipse (a, b, orientation),
    aspect ratio, solidity (area / convex-hull area), fragment count, core offset;
  * storm motion from the track (centred difference of track positions);
  * 6.7 um sampling in elliptical shells scaled by the storm's own ellipse
    (rho = sqrt((u/a)^2 + (v/b)^2); rho <= 1 is the ellipse), split into sectors:
      axis:   'along' (within 45 deg of the long axis) / 'cross'
      motion: 'front' / 'rear' half-planes relative to storm motion, and quarters
              'front_left', 'front_right', 'rear_left', 'rear_right' (left/right
              as seen looking along the direction of motion); 'all' = whole shell

Outputs:
  <prefix>_shape.csv     one row per storm row: shape metrics + motion
  <prefix>_shells.csv    one row per storm row x shell x sector: clear-sky and
                         all-sky 6.7 um BT, clear-sky UTH (median), platform supplying the clear-sky 6.7 um pixels
                         (dominant name, its fraction) and their median view zenith angle,
                         clear fraction, other-storm fraction

Usage: python3 -I storm_wv_shape.py <storms.csv> <gridsat_dir> <out_prefix>
"""
import sys, os
import numpy as np
import pandas as pd
from scipy.ndimage import label as cc_label
from scipy.spatial import ConvexHull

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import storm_wv_pipeline as P

SHELLS = [(0, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 5)]   # in units of the storm ellipse
MAX_KM = 900.0                                          # cap on sampling distance
RHO0 = 0.5                                              # softening for 1/(rho^2 + rho0^2) weights
# usability of the four motion quarters (front_left, front_right, rear_left, rear_right)
QUARTERS = ["front_left", "front_right", "rear_left", "rear_right"]
Q_MIN_CLEAR_PIX = 10        # at least this many clear-sky pixels in the quarter
Q_MAX_OTHER = 0.10          # at most this fraction of the quarter covered by other storms
Q_MOTION_MS = (5.0, 20.0)   # storm motion must lie in this range, else no quarter is usable
KM_DEG = 111.32


def motion(track):
    """Storm motion (deg clockwise from north, m/s) at each track time; centred difference."""
    t = track.sort_values("datetime").reset_index(drop=True)
    lat, lon = t.latitude.values, t.lon360.values
    out = []
    for i in range(len(t)):
        i0, i1 = max(i - 1, 0), min(i + 1, len(t) - 1)
        if i0 == i1:
            out.append((np.nan, np.nan)); continue
        dy = (lat[i1] - lat[i0]) * KM_DEG
        dx = ((lon[i1] - lon[i0] + 180) % 360 - 180) * KM_DEG * np.cos(np.deg2rad(lat[i]))
        dt = (t.datetime[i1] - t.datetime[i0]).total_seconds()
        out.append((np.rad2deg(np.arctan2(dx, dy)) % 360, np.hypot(dx, dy) * 1e3 / dt))
    return pd.DataFrame(out, columns=["motion_dir_deg", "motion_speed_ms"], index=t.datetime)


def process_time(s, path, motions):
    lat, lon, ir, wv, sub = P.load_gridsat(path)
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    sat, names, geo = P.load_wv_platform(path, lat, lon)
    sat[~np.isfinite(wv)] = -1
    s = s.reset_index(drop=True)
    label, fp_flag = P.footprint_labels(s, LAT, LON, ir, return_flag=True)
    clear = P.clear_mask(ir, wv, LAT, LON, sub)
    uth = np.where(clear, P.uth_grid(wv, sat, names, geo, lat, lon), np.nan)   # clear-sky UTH (%)
    nlon = len(lon)
    flat = label.ravel()
    order = np.argsort(flat, kind="stable"); srt = flat[order]
    shape_rows, shell_rows = [], []
    for k in range(len(s)):
        a_, b_ = np.searchsorted(srt, k), np.searchsorted(srt, k, side="right")
        idx = order[a_:b_]
        if len(idx) < 3:
            continue
        fy, fx = np.divmod(idx, nlon)
        lat0 = lat[fy].mean()
        lon0 = (lon[fx[0]] + np.mean((lon[fx] - lon[fx[0]] + 180) % 360 - 180)) % 360
        coslat = np.cos(np.deg2rad(lat0))
        X = ((lon[fx] - lon0 + 180) % 360 - 180) * KM_DEG * coslat
        Y = (lat[fy] - lat0) * KM_DEG
        cov = np.cov(np.vstack([X, Y]))
        ev, evec = np.linalg.eigh(cov)
        a = 2 * np.sqrt(max(ev[1], 1e-6)); b = 2 * np.sqrt(max(ev[0], 1e-6))
        a, b = max(a, 4.0), max(b, 4.0)                          # >= half a pixel
        ex, ey = evec[:, 1]                                      # long-axis unit vector (east, north)
        orient = np.rad2deg(np.arctan2(ex, ey)) % 180            # deg clockwise from north, 0-180
        area = len(idx) * (0.07 * KM_DEG) ** 2 * coslat
        try:
            hx, hy = 0.5 * 0.07 * KM_DEG * coslat, 0.5 * 0.07 * KM_DEG   # pixel corners, not centres
            corners = np.vstack([np.c_[X + sx * hx, Y + sy * hy] for sx in (-1, 1) for sy in (-1, 1)])
            hull = ConvexHull(corners).volume
        except Exception:
            hull = area
        # fragments within the bounding box of the footprint (8-connected)
        sub_mask = np.zeros((fy.max() - fy.min() + 1, ((fx - fx.min()) % nlon).max() + 1), bool)
        sub_mask[fy - fy.min(), (fx - fx.min()) % nlon] = True
        nfrag = cc_label(sub_mask, structure=np.ones((3, 3)))[1]
        jcore = idx[np.nanargmin(ir.ravel()[idx])]
        cy, cx = divmod(int(jcore), nlon)
        cX = ((lon[cx] - lon0 + 180) % 360 - 180) * KM_DEG * coslat
        cY = (lat[cy] - lat0) * KM_DEG
        cell, t = s.cell[k], s.datetime[k]
        mrow = motions.get(cell)
        mdir, mspd = (mrow.loc[t].values if mrow is not None and t in mrow.index else (np.nan, np.nan))
        shape_rows.append(dict(cell=cell, datetime=t, gs_centroid_lat=lat0, gs_centroid_lon=lon0,
                               gs_a_km=a, gs_b_km=b, gs_aspect=a / b, gs_orient_deg=orient,
                               gs_area_km2=area, gs_solidity=area / hull if hull > 0 else np.nan,
                               gs_nfrag=nfrag, core_u_over_a=(cX * ex + cY * ey) / a,
                               core_v_over_b=(-cX * ey + cY * ex) / b,
                               motion_dir_deg=mdir, motion_speed_ms=mspd))

        # ---- elliptical shells around the storm, in local km coordinates
        reach = min(SHELLS[-1][1] * a, MAX_KM)
        rows = np.flatnonzero(np.abs(lat - lat0) <= reach / KM_DEG + 0.1)
        dl = (lon - lon0 + 180) % 360 - 180
        cols = np.flatnonzero(np.abs(dl) <= reach / (KM_DEG * max(coslat, 0.2)) + 0.1)
        Xg = dl[cols][None, :] * KM_DEG * coslat
        Yg = (lat[rows] - lat0)[:, None] * KM_DEG
        u = Xg * ex + Yg * ey                                    # along long axis
        v = -Xg * ey + Yg * ex                                   # across
        rho = np.sqrt((u / a) ** 2 + (v / b) ** 2)
        dist = np.hypot(Xg, Yg)
        ang = np.abs(np.rad2deg(np.arctan2(np.abs(v), np.abs(u))))   # 0 = along axis
        lab_c = label[np.ix_(rows, cols)]
        wv_c, ir_c, cl_c = wv[np.ix_(rows, cols)], ir[np.ix_(rows, cols)], clear[np.ix_(rows, cols)]
        sat_c = sat[np.ix_(rows, cols)]
        uth_c = uth[np.ix_(rows, cols)]
        lat_c = np.broadcast_to(lat[rows][:, None], sat_c.shape)
        lon_c = np.broadcast_to(lon[cols][None, :], sat_c.shape)
        if np.isfinite(mdir):
            mx, my = np.sin(np.deg2rad(mdir)), np.cos(np.deg2rad(mdir))
            front = (Xg * mx + Yg * my) > 0
        else:
            front = None
        # ---- one-number summaries over rho <= 5, for comparison of weightings
        req = np.sqrt(a * b)                                     # equivalent circular radius
        region = (rho <= SHELLS[-1][1]) & (dist <= MAX_KM)
        circ = (dist <= SHELLS[-1][1] * req) & (dist <= MAX_KM)
        w_ell = 1.0 / (rho ** 2 + RHO0 ** 2)
        w_circ = 1.0 / ((dist / req) ** 2 + RHO0 ** 2)
        okc = np.isfinite(wv_c) & cl_c
        oka = np.isfinite(wv_c)
        summ = {}
        for tag, zone, w in [("ell", region, w_ell), ("circ", circ, w_circ)]:
            zc, za = zone & okc, zone & oka
            summ[f"{tag}_wv_clear_wmean"] = float((w[zc] * wv_c[zc]).sum() / w[zc].sum()) if zc.any() else np.nan
            summ[f"{tag}_wv_clear_mean"] = float(wv_c[zc].mean()) if zc.any() else np.nan
            summ[f"{tag}_wv_clear_median"] = float(np.median(wv_c[zc])) if zc.any() else np.nan
            zu = zc & np.isfinite(uth_c)
            summ[f"{tag}_uth_clear_wmean"] = float((w[zu] * uth_c[zu]).sum() / w[zu].sum()) if zu.any() else np.nan
            summ[f"{tag}_uth_clear_mean"] = float(uth_c[zu].mean()) if zu.any() else np.nan
            summ[f"{tag}_uth_clear_median"] = float(np.median(uth_c[zu])) if zu.any() else np.nan
            summ[f"{tag}_wv_all_wmean"] = float((w[za] * wv_c[za]).sum() / w[za].sum()) if za.any() else np.nan
            summ[f"{tag}_wv_all_mean"] = float(wv_c[za].mean()) if za.any() else np.nan
            summ[f"{tag}_clear_frac"] = float(cl_c[zone].mean()) if zone.any() else np.nan
            summ[f"{tag}_clear_wfrac"] = float(w[zone & cl_c].sum() / w[zone].sum()) if zone.any() else np.nan
            nm, fr, vz = P.platform_summary(sat_c[zc], lat_c[zc], lon_c[zc], names, geo)
            summ[f"{tag}_wv_platform"], summ[f"{tag}_wv_platform_frac"], summ[f"{tag}_vza"] = nm, fr, vz
        shape_rows[-1].update(summ)
        sectors = {"all": np.ones_like(rho, bool), "along": ang < 45, "cross": ang >= 45}
        if front is not None:
            right = (Xg * my - Yg * mx) > 0                      # right of the direction of motion
            sectors.update(front=front, rear=~front,
                           front_left=front & ~right, front_right=front & right,
                           rear_left=~front & ~right, rear_right=~front & right)
        for r0, r1 in SHELLS:
            shell = (rho > r0) & (rho <= r1) & (dist <= MAX_KM)
            if r0 == 0:
                shell = shell | (lab_c == k)                     # include the footprint itself
            for sname, sec in sectors.items():
                z = shell & sec
                n = int(z.sum())
                if n == 0:
                    continue
                zcl = z & cl_c
                wcl = wv_c[zcl]
                ucl = uth_c[zcl]
                ucl = ucl[np.isfinite(ucl)]
                wall = wv_c[z]
                nm, fr, vz = P.platform_summary(sat_c[zcl], lat_c[zcl], lon_c[zcl], names, geo)
                shell_rows.append(dict(
                    cell=cell, datetime=t, shell=f"{r0}-{r1}", sector=sector_name(sname), npix=n,
                    wv_clear=float(np.median(wcl)) if len(wcl) else np.nan,
                    uth_clear=float(np.median(ucl)) if len(ucl) else np.nan,
                    wv_platform=nm, wv_platform_frac=fr, vza=vz,
                    wv_allsky=float(np.nanmedian(wall)) if np.isfinite(wall).any() else np.nan,
                    clear_frac=float(cl_c[z].mean()),
                    cold_frac=float(np.nanmean(ir_c[z] < P.COLD)),
                    other_frac=float(np.mean((lab_c[z] >= 0) & (lab_c[z] != k)))))
    return pd.DataFrame(shape_rows), pd.DataFrame(shell_rows)


def sector_name(s):
    return s


def add_quarter_flags(shape, shells):
    """Flag usable motion quarters.

    shells gains: n_clear (clear-sky pixel count) and q_usable (1/0 for the four quarter
    sectors, NaN for other sectors). shape gains, per shell, nq_<shell> = number of
    usable quarters (0-4) and qmask_<shell> = which ones, as bits
    (1 front_left, 2 front_right, 4 rear_left, 8 rear_right).
    A quarter is usable when it has >= Q_MIN_CLEAR_PIX clear pixels, a clear-sky value,
    <= Q_MAX_OTHER other-storm cover, and the storm moves within Q_MOTION_MS."""
    shells = shells.copy()
    shells["n_clear"] = np.rint(shells.npix * shells.clear_frac).astype("Int64")
    spd = shape.set_index(["cell", "datetime"]).motion_speed_ms
    sp = spd.reindex(pd.MultiIndex.from_frame(shells[["cell", "datetime"]])).values
    moving = (sp >= Q_MOTION_MS[0]) & (sp <= Q_MOTION_MS[1])
    isq = shells.sector.isin(QUARTERS)
    ok = (isq & moving & shells.wv_clear.notna() & (shells.n_clear >= Q_MIN_CLEAR_PIX).fillna(False)
          & (shells.other_frac <= Q_MAX_OTHER))
    shells["q_usable"] = np.where(isq, ok.astype(int), np.nan)
    bit = shells.sector.map({q: 2 ** i for i, q in enumerate(QUARTERS)}).fillna(0).astype(int)
    shells["_bit"] = np.where(ok, bit, 0)
    agg = (shells[isq].groupby(["cell", "datetime", "shell"])
           .agg(nq=("q_usable", "sum"), qmask=("_bit", "sum")).reset_index())
    agg[["nq", "qmask"]] = agg[["nq", "qmask"]].astype(int)
    wide = agg.pivot(index=["cell", "datetime"], columns="shell", values=["nq", "qmask"])
    wide.columns = [f"{a}_{b}" for a, b in wide.columns]
    shape = shape.drop(columns=[c for c in shape.columns if c.startswith(("nq_", "qmask_"))], errors="ignore")
    shape = shape.merge(wide.reset_index(), on=["cell", "datetime"], how="left")
    for c in wide.columns:                       # storms with no quarters sampled -> 0
        shape[c] = shape[c].fillna(0).astype(int)
    return shape, shells.drop(columns="_bit")


def main(csv, gdir, prefix):
    storms = P.read_storms(csv)
    files = P.gridsat_files(gdir)
    motions = {c: motion(g) for c, g in storms.groupby("cell")}
    shapes, shells = [], []
    for t, grp in storms.groupby("datetime"):
        if t not in files:
            continue
        a, b = process_time(grp, files[t], motions)
        shapes.append(a); shells.append(b)
        print(t, len(a), "storms")
    sh = pd.concat(shapes, ignore_index=True)
    shl = pd.concat(shells, ignore_index=True)
    sh = sh.merge(storms[["cell", "datetime", "radius", "semi_major", "semi_minor",
                          "eccentricity", "inclination", "wind_dir", "wind_speed"]],
                  on=["cell", "datetime"], how="left")
    sh, shl = add_quarter_flags(sh, shl)
    sh.to_csv(f"{prefix}_shape.csv", index=False, date_format="%Y-%m-%d %H:%M:%S")
    shl.to_csv(f"{prefix}_shells.csv", index=False, date_format="%Y-%m-%d %H:%M:%S")
    print("wrote", f"{prefix}_shape.csv", len(sh), "and", f"{prefix}_shells.csv")


if __name__ == "__main__":
    main(*sys.argv[1:4])
