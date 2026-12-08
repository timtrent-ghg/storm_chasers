"""Map GridSat-B1 6.7 um water vapour onto tracked convective storms (along-track).

For every storm row (one storm at one 3-hourly time) whose time has a GridSat file:
  1. Footprint: GridSat pixels with IR < 245 K inside the storm's bounding box,
     each cold pixel given to the nearest storm centroid (stand-in for the tobac
     watershed segmentation, which is not stored in the CSV).
     Storms with no GridSat pixel colder than 245 K (marginal features) get the
     coldest pixels in their box instead, sized from the tracked pixel_count, and
     fp_flag = 1 (0 = standard, 2 = none).
  2. In-footprint 6.7 um statistics and WV - IR (overshooting-top signal).
  3. 3x3 and 5x5 pixel boxes centred on (a) the coldest GridSat pixel in the
     footprint ("core") and (b) the track point itself ("pt").
  4. Rings at fixed distances from the storm edge: clear-sky 6.7 um BT and UTH
     (median), clear fraction.

Every 6.7 um sample also records the platform that supplied the 6.7 um pixels
(GridSat satid_wv: nadir-most satellite) and the view zenith angle from that
platform, so UTH can also be recomputed offline with other coefficients. UTH is computed
here for clear-sky pixels only (wv_uth.py: FIDUCEO method, coefficients by satellite
and view angle from uth_coef/).

Usage:
  python3 -I storm_wv_pipeline.py <storms.csv> <gridsat_dir> <out.csv>
"""
import sys, glob, os, re
import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree
from scipy.ndimage import distance_transform_edt, minimum_filter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wv_uth  # noqa: E402

COLD = 245.0          # K, storm (anvil) threshold, as in the tracking
CLEAR = 260.0         # K, IR threshold for clear sky (5x5 minimum)
RINGS_KM = [(0, 100), (100, 200), (200, 400), (400, 800)]
BOXES = [3, 5, 7, 9, 11]   # odd pixel boxes (0.07 deg pixels; 11x11 ~ 86 km)
LAT_MAX = 60.0
BT_MIN_VALID = 160.0  # K; colder IR/WV pixels are isolated bad values (e.g. 117 K spikes) -> NaN
PAD = 0.1             # deg, padding on the CSV bounding boxes (0.1 deg source grid)
KMAX = 5              # square rings k = 0..KMAX (11x11 box)
D0_KM = 0.07 * 111.32  # softening for 1/(d^2 + d0^2) weights (1 pixel)
FALLBACK_AREA_RATIO = (0.1 / 0.07) ** 2   # tracked 0.1 deg pixels -> GridSat 0.07 deg pixels
VZA_MAX = None        # deg, e.g. 45.0 to keep near-nadir views only for clear-sky stats
R_E, H_GEO = 6371.0, 35786.0


# ----------------------------------------------------------------------------- geometry
def unit_vec(lat, lon):
    la, lo = np.deg2rad(lat), np.deg2rad(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], axis=-1)


def gc_km(lat1, lon1, lat2, lon2):
    la1, la2 = np.deg2rad(lat1), np.deg2rad(lat2)
    c = np.sin(la1) * np.sin(la2) + np.cos(la1) * np.cos(la2) * np.cos(np.deg2rad(lon2 - lon1))
    return R_E * np.arccos(np.clip(c, -1, 1))


def cos_vza(lat2d, lon2d, sublons):
    """cos(view zenith) from the nearest geostationary sub-satellite longitude."""
    best = np.zeros(np.broadcast(lat2d, lon2d).shape)
    for sl in sublons:
        la, lo = np.deg2rad(lat2d), np.deg2rad(lon2d - sl)
        c = np.cos(la) * np.cos(lo)
        r = R_E + H_GEO
        d = np.sqrt(R_E**2 + r**2 - 2 * R_E * r * c)
        best = np.maximum(best, np.clip((r * c - R_E) / d, 0, 1))
    return best


def in_lon_range(lon, lo, hi):
    """lon, lo, hi in 0-360; handles boxes that wrap through 0/360."""
    return np.where(hi >= lo, (lon >= lo) & (lon <= hi), (lon >= lo) | (lon <= hi))


# ----------------------------------------------------------------------------- inputs
def gridsat_files(gdir):
    out = {}
    for f in glob.glob(os.path.join(gdir, "GRIDSAT-B1*.nc")):
        m = re.search(r"(\d{4})[._](\d{2})[._](\d{2})[._](\d{2})", os.path.basename(f))
        if m:
            out[pd.Timestamp(f"{m[1]}-{m[2]}-{m[3]} {m[4]}:00")] = f
    return dict(sorted(out.items()))


def read_storms(csv):
    s = pd.read_csv(csv, low_memory=False)
    s["datetime"] = pd.to_datetime(s["datetime"])
    s["lon360"] = s["longitude"] % 360
    return s


def load_gridsat(path):
    """lat (asc), lon (0-360 asc), IR, WV, sub-satellite longitudes; 60S-60N."""
    ds = xr.open_dataset(path).squeeze()
    ds = ds[["irwin_cdr", "irwvp", "satlon"]].sel(lat=slice(-LAT_MAX, LAT_MAX))
    lon360 = (ds.lon.values + 360) % 360
    order = np.argsort(lon360)
    ir = ds.irwin_cdr.values[:, order].astype("float32")
    wv = ds.irwvp.values[:, order].astype("float32")
    sublons = [float(s) for s in np.atleast_1d(ds.satlon.values) if np.isfinite(s)]
    ir[ir < BT_MIN_VALID] = np.nan
    wv[wv < BT_MIN_VALID] = np.nan
    return ds.lat.values, lon360[order], ir, wv, sublons


def vza_from_sublon(lat2d, lon2d, sublon, sublat=0.0):
    """View zenith angle (deg) from a geostationary satellite at (sublat, sublon)."""
    la, lo, s0 = np.deg2rad(lat2d), np.deg2rad(lon2d - sublon), np.deg2rad(sublat)
    c = np.sin(la) * np.sin(s0) + np.cos(la) * np.cos(s0) * np.cos(lo)
    r = R_E + H_GEO
    d = np.sqrt(R_E**2 + r**2 - 2 * R_E * r * c)
    return np.rad2deg(np.arccos(np.clip((r * c - R_E) / d, -1, 1))).astype("float32")


def load_wv_platform(path, lat, lon):
    """Platform supplying each 6.7 um pixel.

    Returns (sat, names, geo): sat is an int8 grid of indices into names (-1 = none) on
    the same lat/lon (0-360, ascending) grid as load_gridsat; geo is an (Ngeo, 2) array
    of sub-satellite (lat, lon). GridSat packs satid_wv as an unsigned byte
    u = 15*primary + secondary (14 = none); the primary (nadir-most) satellite supplies
    the pixel. Files without satid_wv (old subsets) fall back to the nearest
    sub-satellite longitude, and the names then carry the suffix ' (nearest)'."""
    ds = xr.open_dataset(path, mask_and_scale=False).squeeze()
    names = [n.decode().strip() if isinstance(n, bytes) else str(n).strip()
             for n in np.atleast_1d(ds.satname.values).ravel()]
    sublon = np.atleast_1d(ds.satlon.values).astype(float).ravel()
    sublat = (np.atleast_1d(ds.satlat.values).astype(float).ravel() if "satlat" in ds
              else np.zeros_like(sublon))
    sublat = np.where(np.abs(sublat) <= 20, sublat, 0.0)          # outside valid_range = fill
    sublon = np.where(np.abs(sublon) <= 360, sublon, np.nan)
    rows = np.searchsorted(ds.lat.values, lat)
    order = np.argsort((ds.lon.values + 360) % 360)
    if "satid_wv" in ds:
        prim = (ds.satid_wv.values[rows][:, order].astype(np.int16) % 256) // 15
        sat = np.where(prim < len(names), prim, -1).astype(np.int8)
    else:
        sat = np.full((len(lat), len(lon)), -1, np.int8)
        best = np.full(len(lon), np.inf)
        col = np.zeros(len(lon), np.int8)
        for i, sl in enumerate(sublon):
            if np.isfinite(sl):
                d = np.abs((lon - sl % 360 + 180) % 360 - 180)
                col[d < best], best = i, np.minimum(best, d)
        sat[:] = col[None, :]
        names = [f"{n} (nearest)" for n in names]
    return sat, names, np.c_[sublat, sublon]


def pixel_vza(sat_vals, lat_vals, lon_vals, geo):
    """View zenith angle (deg) of each pixel from the platform that supplied it."""
    out = np.full(len(sat_vals), np.nan, np.float32)
    for i in np.unique(sat_vals[sat_vals >= 0]):
        m = sat_vals == i
        if np.isfinite(geo[i, 1]):
            out[m] = vza_from_sublon(lat_vals[m], lon_vals[m], geo[i, 1], geo[i, 0])
    return out


def platform_summary(sat_vals, lat_vals, lon_vals, names, geo):
    """Dominant platform name, its fraction, and median view zenith angle of a set of
    pixels (each pixel's angle from its own platform)."""
    keep = sat_vals >= 0
    sat_vals, lat_vals, lon_vals = sat_vals[keep], lat_vals[keep], lon_vals[keep]
    if not len(sat_vals):
        return "", np.nan, np.nan
    cnt = np.bincount(sat_vals.astype(int), minlength=len(names))
    k = int(cnt.argmax())
    v = pixel_vza(sat_vals, lat_vals, lon_vals, geo)
    v = v[np.isfinite(v)]
    return names[k], float(cnt[k] / len(sat_vals)), float(np.median(v)) if len(v) else np.nan


_UTH_WARNED = set()


def uth_grid(wv, sat, names, geo, lat, lon):
    """UTH (%) for every pixel with a 6.7 um value (FIDUCEO method, see wv_uth.py).
    Use it only where the sky is clear: cloud makes the 6.7 um BT a cloud-top temperature."""
    miss = [n for n in wv_uth.missing(names) if n not in _UTH_WARNED]
    if miss:
        _UTH_WARNED.update(miss)
        print("UTH: no coefficients for", ", ".join(miss), "- their pixels get no UTH", file=sys.stderr)
    return wv_uth.uth_grid(wv, sat, names, geo, lat, lon, pixel_vza)


def clear_mask(ir, wv, LAT=None, LON=None, sublons=None):
    ok = (minimum_filter(np.nan_to_num(ir, nan=0.0), size=5) >= CLEAR) & np.isfinite(wv)
    if VZA_MAX is not None:
        ok &= np.rad2deg(np.arccos(cos_vza(LAT, LON, sublons))) <= VZA_MAX
    return ok


# ----------------------------------------------------------------------------- footprints
def footprint_labels(s, LAT, LON, ir, return_flag=False):
    """Label image: row index in s of the storm owning each footprint pixel, -1 elsewhere.
    s needs latitude, lon360, min_lat, max_lat, min_lon, max_lon (0-360); pixel_count is
    used for the marginal fallback when present.

    Standard footprint: pixels with IR < COLD inside the storm's padded bounding box,
    each cold pixel given to the nearest storm centroid.
    Marginal fallback, for storms left with no pixels (features only just colder than
    COLD in the tracking data, which GridSat sees a few K warmer): the N coldest
    unclaimed GridSat pixels in the padded bounding box, N = the tracked pixel_count
    converted to GridSat pixels (x FALLBACK_AREA_RATIO), at least 1.

    With return_flag=True also returns fp_flag per storm row:
      0 standard footprint (IR < COLD), 1 marginal fallback, 2 none (no tracked box in
      the CSV row, or no valid IR in it)."""
    ci = np.flatnonzero(np.isfinite(ir) & (ir < COLD))
    label = np.full(ir.shape, -1, dtype=np.int32)
    flag = np.full(len(s), 2, np.int8)
    if len(ci):
        tree = cKDTree(unit_vec(s.latitude.values, s.lon360.values))
        _, nearest = tree.query(unit_vec(LAT.ravel()[ci], LON.ravel()[ci]))
        plat, plon = LAT.ravel()[ci], LON.ravel()[ci]
        inbox = ((plat >= s.min_lat.values[nearest] - PAD) & (plat <= s.max_lat.values[nearest] + PAD) &
                 in_lon_range(plon, (s.min_lon.values[nearest] - PAD) % 360, (s.max_lon.values[nearest] + PAD) % 360))
        label.ravel()[ci[inbox]] = nearest[inbox]
        flag[np.unique(nearest[inbox])] = 0
    lat, lon = LAT[:, 0], LON[0, :]
    npc = s["pixel_count"].values if "pixel_count" in s else np.ones(len(s))
    for k in np.flatnonzero(flag != 0):
        r0, r1 = np.searchsorted(lat, s.min_lat.values[k] - PAD), np.searchsorted(lat, s.max_lat.values[k] + PAD, "right")
        cols = np.flatnonzero(in_lon_range(lon, (s.min_lon.values[k] - PAD) % 360, (s.max_lon.values[k] + PAD) % 360))
        if r1 <= r0 or not len(cols):
            continue
        sub_ir, sub_lab = ir[r0:r1][:, cols], label[r0:r1][:, cols]
        cand = np.flatnonzero(np.isfinite(sub_ir).ravel() & (sub_lab.ravel() < 0))
        if not len(cand):
            continue
        n = int(min(len(cand), max(1, round(float(np.nan_to_num(npc[k], nan=1.0)) * FALLBACK_AREA_RATIO))))
        pick = cand[np.argsort(sub_ir.ravel()[cand], kind="stable")[:n]]
        pr, pc = np.divmod(pick, len(cols))
        label[r0 + pr, cols[pc]] = k
        flag[k] = 1
    return (label, flag) if return_flag else label


def groups(flat_ids, n):
    """Indices of flat_ids grouped by value 0..n-1."""
    order = np.argsort(flat_ids, kind="stable")
    srt = flat_ids[order]
    a, b = np.searchsorted(srt, np.arange(n)), np.searchsorted(srt, np.arange(n), side="right")
    return [order[i:j] for i, j in zip(a, b)]


def nanstats(x, prefix):
    x = x[np.isfinite(x)]
    if not len(x):
        return {}
    return {f"{prefix}_mean": float(x.mean()), f"{prefix}_min": float(x.min()),
            f"{prefix}_std": float(x.std())}


def ring_profile(wv, ir, i0, j0, lat, nlon):
    """Square-ring statistics about pixel (i0, j0) and the 1/(d^2+d0^2) weighted means."""
    nlat = wv.shape[0]
    rr = np.clip(np.arange(i0 - KMAX, i0 + KMAX + 1), 0, nlat - 1)
    cc = np.arange(j0 - KMAX, j0 + KMAX + 1) % nlon
    bw, bi = wv[np.ix_(rr, cc)], ir[np.ix_(rr, cc)]
    y, x = np.mgrid[-KMAX:KMAX + 1, -KMAX:KMAX + 1]
    k = np.maximum(abs(x), abs(y))
    px = 0.07 * 111.32
    d2 = (y * px) ** 2 + (x * px * np.cos(np.deg2rad(lat[i0]))) ** 2
    prof = []
    for kk in range(KMAX + 1):
        w_, i_ = bw[k == kk], bi[k == kk]
        ok = np.isfinite(w_)
        prof.append(dict(k=kk, n=int(ok.sum()),
                         wv_mean=float(w_[ok].mean()) if ok.any() else np.nan,
                         wv_std=float(w_[ok].std()) if ok.any() else np.nan,
                         ir_mean=float(np.nanmean(i_)) if np.isfinite(i_).any() else np.nan))
    w = 1.0 / (d2 + D0_KM ** 2)
    okw, oki = np.isfinite(bw), np.isfinite(bi)
    wm = float((w * np.where(okw, bw, 0)).sum() / w[okw].sum()) if okw.any() else np.nan
    im = float((w * np.where(oki, bi, 0)).sum() / w[oki].sum()) if oki.any() else np.nan
    return prof, wm, im


# ----------------------------------------------------------------------------- one time step
def process_time(storms, path):
    lat, lon, ir, wv, sublons = load_gridsat(path)
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    sat, names, geo = load_wv_platform(path, lat, lon)
    sat[~np.isfinite(wv)] = -1
    f_sat, f_lat, f_lon = sat.ravel(), LAT.ravel(), LON.ravel()
    s = storms.reset_index(drop=True)
    label, fp_flag = footprint_labels(s, LAT, LON, ir, return_flag=True)

    # distance to nearest storm pixel and its owner (each pixel belongs to one storm)
    _, (iy, ix) = distance_transform_edt(label < 0, return_indices=True)
    owner = label[iy, ix]
    dist = gc_km(LAT, LON, lat[iy], lon[ix])
    clear = clear_mask(ir, wv, LAT, LON, sublons)
    wv_clear = np.where(clear, wv, np.nan)
    f_uthc = np.where(clear, uth_grid(wv, sat, names, geo, lat, lon), np.nan).ravel()

    f_ir, f_wv, f_wvc, f_dist = ir.ravel(), wv.ravel(), wv_clear.ravel(), dist.ravel()
    own = groups(label.ravel(), len(s))
    near = groups(owner.ravel(), len(s))
    px_area = (0.07 * 111.32) ** 2 * np.cos(np.deg2rad(LAT.ravel()))
    nlat, nlon = len(lat), len(lon)
    pi = np.clip(np.rint((s.latitude.values - lat[0]) / (lat[1] - lat[0])).astype(int), 0, nlat - 1)
    pj = np.rint((s.lon360.values - lon[0]) / (lon[1] - lon[0])).astype(int) % nlon

    def box(i0, j0, n, k):
        h = n // 2
        rr = np.clip(np.arange(i0 - h, i0 + h + 1), 0, nlat - 1)
        cc = np.arange(j0 - h, j0 + h + 1) % nlon
        bw, bi = wv[np.ix_(rr, cc)].ravel(), ir[np.ix_(rr, cc)].ravel()
        return bw, bi, float(np.mean(label[np.ix_(rr, cc)] == k))

    rows, profs = [], []
    for k in range(len(s)):
        idx = own[k]
        r = {"gs_npix": len(idx), "gs_area_km2": float(px_area[idx].sum()), "fp_flag": int(fp_flag[k])}
        if len(idx):
            r["gs_ir_min"] = float(np.nanmin(f_ir[idx]))
            r["gs_ir_max"] = float(np.nanmax(f_ir[idx]))
            w = f_wv[idx]
            ok = np.isfinite(w)
            r["wv_valid_frac"] = float(ok.mean())
            nm, fr, vz = platform_summary(f_sat[idx][ok], f_lat[idx][ok], f_lon[idx][ok], names, geo)
            r.update(wv_platform=nm, wv_platform_frac=fr, wv_vza=vz)
            if ok.any():
                r.update(wv_min=float(w[ok].min()), wv_mean=float(w[ok].mean()),
                         wv_p10=float(np.percentile(w[ok], 10)), wv_p50=float(np.median(w[ok])),
                         wv_p90=float(np.percentile(w[ok], 90)))
                dd = w[ok] - f_ir[idx][ok]
                r.update(wvmir_max=float(dd.max()), ot_npix=int((dd > 0).sum()), ot_frac=float((dd > 0).mean()))
            # core = coldest IR pixel in the footprint
            jcore = idx[np.nanargmin(f_ir[idx])]
            ci, cj = divmod(int(jcore), nlon)
            # footprint centroid (area-weighted, on the sphere)
            fy, fx = np.divmod(idx, nlon)
            v = unit_vec(lat[fy], lon[fx]).T @ px_area[idx]
            clat_ = np.rad2deg(np.arctan2(v[2], np.hypot(v[0], v[1])))
            clon_ = np.rad2deg(np.arctan2(v[1], v[0])) % 360
            gi = int(np.clip(np.rint((clat_ - lat[0]) / (lat[1] - lat[0])), 0, nlat - 1))
            gj = int(np.rint((clon_ - lon[0]) / (lon[1] - lon[0]))) % nlon
            r["centroid_lat"], r["centroid_lon"] = float(clat_), float(clon_)
            centres = {"core": (ci, cj), "centroid": (gi, gj), "pt": (pi[k], pj[k])}
        else:
            centres = {"pt": (pi[k], pj[k])}
        for cname, (a_, b_) in centres.items():
            prof, wm, im = ring_profile(wv, ir, a_, b_, lat, nlon)
            r[f"{cname}_wv_wmean"], r[f"{cname}_ir_wmean"] = wm, im
            sc = int(sat[a_, b_])
            r[f"{cname}_wv_platform"] = names[sc] if sc >= 0 else ""
            r[f"{cname}_vza"] = float(pixel_vza(np.array([sc]), np.array([lat[a_]]), np.array([lon[b_]]), geo)[0])
            for p_ in prof:
                profs.append(dict(cell=s.cell[k], datetime=s.datetime[k], centre=cname, **p_))
        if len(idx):
            r["core_lat"], r["core_lon"] = float(lat[ci]), float(lon[cj])
            r["core_offset_km"] = float(gc_km(s.latitude[k], s.lon360[k], lat[ci], lon[cj]))
            for n in BOXES:
                bw, bi, fin = box(ci, cj, n, k)
                r.update(nanstats(bw, f"core{n}_wv"))
                r[f"core{n}_ir_mean"] = float(np.nanmean(bi))
        for n in BOXES:
            bw, bi, fin = box(pi[k], pj[k], n, k)
            r.update(nanstats(bw, f"pt{n}_wv"))
            r[f"pt{n}_ir_min"] = float(np.nanmin(bi)) if np.isfinite(bi).any() else np.nan
            r[f"pt{n}_cold_frac"] = float(np.nanmean(bi < COLD)) if np.isfinite(bi).any() else np.nan
            r[f"pt{n}_in_storm_frac"] = fin
        ridx = near[k]
        for a, b in RINGS_KM:
            sel = ridx[(f_dist[ridx] > a) & (f_dist[ridx] <= b)]
            u = f_wvc[sel]
            u = u[np.isfinite(u)]
            tag = f"{a}_{b}km"
            r[f"wvbt_{tag}"] = float(np.median(u)) if len(u) else np.nan
            uu = f_uthc[sel]
            uu = uu[np.isfinite(uu)]
            r[f"uth_{tag}"] = float(np.median(uu)) if len(uu) else np.nan
            r[f"clear_frac_{tag}"] = float(len(u) / len(sel)) if len(sel) else np.nan
            csel = sel[np.isfinite(f_wvc[sel])]
            nm, fr, vz = platform_summary(f_sat[csel], f_lat[csel], f_lon[csel], names, geo)
            r[f"wv_platform_{tag}"], r[f"wv_platform_frac_{tag}"], r[f"vza_{tag}"] = nm, fr, vz
        rows.append(r)
    return pd.concat([s, pd.DataFrame(rows)], axis=1), pd.DataFrame(profs)


def main(csv, gdir, out):
    storms = read_storms(csv)
    files = gridsat_files(gdir)
    parts, profs = [], []
    for t, grp in storms.groupby("datetime"):
        if t in files:
            res_t, prof_t = process_time(grp, files[t])
            parts.append(res_t); profs.append(prof_t)
            print(t, len(grp), "storms")
        else:
            parts.append(grp)
    res = pd.concat(parts, ignore_index=True).sort_values(["cell", "datetime"])
    res["has_gridsat"] = res["datetime"].isin(list(files))
    res.drop(columns="lon360").to_csv(out, index=False)
    prof_out = out.replace(".csv", "_profiles.csv")
    pd.concat(profs, ignore_index=True).sort_values(["cell", "datetime", "centre", "k"]).to_csv(prof_out, index=False)
    print("wrote", prof_out)
    print("wrote", out, len(res), "rows;", int(res.has_gridsat.sum()), "with GridSat")


if __name__ == "__main__":
    main(*sys.argv[1:4])
