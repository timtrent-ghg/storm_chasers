"""Drying times near storms: storm-minus-control composite of the local 6.7 um evolution.

Reads monthly files storms_gridsat_wv_YYYY-MM.nc and, for each zone (footprint and the
four distance rings), averages the clear-sky 6.7 um brightness-temperature anomaly
from -24 h to +48 h around each storm point, for the storm and for its same-place,
same-time-of-day control on another day. The storm-minus-control curve after the
moistening peak is fitted with A*exp(-t/tau) + C; tau is the drying (e-folding) time.

Selection (defaults):
  * fp_flag == 0 (standard footprint) and |latitude| <= --lat-max (30)
  * per zone and time: other_frac < 0.1, self_frac < 0.1, clear_frac >= 0.2
    (as in the September 1995 test), for storm and control separately
  * per zone and time: storm and control 6.7 um from the same satellite, so
    inter-satellite biases cancel; '(nearest)' platform guesses are dropped
  * per zone and time: median view zenith angle <= --vza-max (65 deg) for both
    storm and control; 6.7 um BTs from slanted views are biased cold (limb darkening:
    the longer path moves the weighting function up to colder levels)
  * anomaly = value minus the median over -24 to -12 h (baseline); |anomaly| < 15 K
Uncertainty: bootstrap over storms (cells), not rows, because rows of one storm are
not independent. Intervals are 5-95 %.

Outputs in --out:
  checks.csv        fp_flag shares, satellites, control shifts, rows/cells used
  curves.csv        storm, control and difference by zone and dt_hours, with intervals
  zone_fits.csv     tau and fit parameters by zone
  group_fits.csv    tau for the 0-100 km ring by group (surface, size, depth,
                    month, satellite)
  fig_drying_times.png / .pdf   three-panel figure

--quantity uth does the same with clear-sky UTH (%RH, local_/control_uth_clear); the
outputs then end in _uth (fig_drying_times_uth.png, curves_uth.csv, ...).

Usage:
  python3 analysis/drying_times.py work_1995/monthly/storms_gridsat_wv_1995-0[1-5].nc --out results_1995_jan-may
"""
import argparse, glob, os, warnings
import numpy as np
import pandas as pd
import xarray as xr
from scipy import sparse
from scipy.optimize import curve_fit

ZONES = ["footprint", "0_100km", "100_200km", "200_400km", "400_800km"]
ZLAB = {"footprint": "footprint", "0_100km": "0–100 km", "100_200km": "100–200 km",
        "200_400km": "200–400 km", "400_800km": "400–800 km"}
ZCOL = {"footprint": "#3b0f70", "0_100km": "#8c2981", "100_200km": "#de4968",
        "200_400km": "#fe9f6d", "400_800km": "#b8b8b8"}
RING = "0_100km"
QUANT = {
    # sign: internal series = sign * anomaly, so that moistening is always negative inside the
    # fitting code (BT falls when the air moistens, UTH rises); plots show the real sign.
    "bt": dict(var="wv_clear", sign=1.0, unit="K", cap=15.0, amax=20.0, cmax=5.0,
               anom="Clear-sky 6.7 µm BT anomaly (K)", diff="Storm minus control (K)", suffix=""),
    "uth": dict(var="uth_clear", sign=-1.0, unit="%RH", cap=60.0, amax=100.0, cmax=30.0,
                anom="Clear-sky UTH anomaly (%RH)", diff="Storm minus control (%RH)", suffix="_uth"),
}
Q = QUANT["bt"]
VZA_STATS = [0, 0]        # samples with a matched clear-sky value, of which removed by --vza-max


# ----------------------------------------------------------------------------- loading
def _txt(a):
    return np.char.strip(np.asarray(a).astype("S").astype(str))


def anomaly(x, ok):
    """x, ok: (n, dt, zone). Anomaly from the -24..-12 h median, NaN where not ok."""
    x = np.where(ok, x, np.nan)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            base = np.nanmedian(x[:, BASE, :], axis=1, keepdims=True)
    a = x - base
    a[~(np.abs(a) < Q["cap"])] = np.nan
    return (Q["sign"] * a).astype(np.float32)


def load(files, lat_max, allow_nearest=False, vza_max=65.0):
    global BASE
    metas, aS_all, aC_all, checks = [], [], [], []
    for f in files:
        with xr.open_dataset(f) as d:
            dts = d.dt_hours.values
            BASE = (dts >= -24) & (dts <= -12)
            zones = list(d.zone.values.astype(str))
            zi = [zones.index(z) for z in ZONES]
            m = pd.DataFrame({
                "cell": d.cell.values.astype(np.int64), "datetime": pd.to_datetime(d.datetime.values),
                "latitude": d.latitude.values, "fp_flag": d.fp_flag.values,
                "land_water_mask": _txt(d.land_water_mask.values) if "land_water_mask" in d else "",
                "gs_area_km2": d.gs_area_km2.values, "minTB_feature": d.minTB_feature.values,
                "shift": d.control_shift_days.values if "control_shift_days" in d else -99,
                "platform": _txt(d.wv_platform.values),
                "month": str(d.attrs.get("month", os.path.basename(f)[-10:-3]))})
            checks.append(m[["fp_flag", "platform", "shift", "month"]])
            keep = ((m.fp_flag == 0) & (m.latitude.abs() <= lat_max) & (m["shift"] != -99)).values
            if f"control_{Q['var']}" not in d:
                print(f"{os.path.basename(f)}: no control variables (rebuild with the current "
                      "build_monthly_nc.py); skipped")
                continue
            idx = np.flatnonzero(keep)
            if not len(idx):
                continue
            sub = d.isel(obs=idx, zone=zi)

            def ok(p):
                return ((sub[f"{p}_other_frac"] < 0.1) & (sub[f"{p}_self_frac"] < 0.1)
                        & (sub[f"{p}_clear_frac"] >= 0.2)).values
            pS, pC = _txt(sub.local_wv_platform.values), _txt(sub.control_wv_platform.values)
            if allow_nearest:                     # old GridSat subsets without satid_wv
                pS, pC = np.char.replace(pS, " (nearest)", ""), np.char.replace(pC, " (nearest)", "")
            same = (pS == pC) & (pS != "") & ~np.char.endswith(pS, "(nearest)")
            if vza_max is not None:                    # slanted views are not comparable
                with np.errstate(invalid="ignore"):
                    view = (sub.local_vza.values <= vza_max) & (sub.control_vza.values <= vza_max)
                hasS = np.isfinite(sub[f"local_{Q['var']}"].values) & same
                VZA_STATS[0] += int(hasS.sum()); VZA_STATS[1] += int((hasS & ~view).sum())
                same = same & view
            aS = anomaly(sub[f"local_{Q['var']}"].values, ok("local") & same)
            aC = anomaly(sub[f"control_{Q['var']}"].values, ok("control") & same)
            checks[-1] = checks[-1].assign(platform_match=np.nan)
            checks[-1].loc[idx, "platform_match"] = same[:, list(dts).index(0) if 0 in dts else 0, 1].astype(float)
        if allow_nearest:
            m["platform"] = m.platform.str.replace(" (nearest)", "", regex=False)
        metas.append(m.iloc[idx].reset_index(drop=True)); aS_all.append(aS); aC_all.append(aC)
        print(f"{os.path.basename(f)}: {len(idx)} of {len(m)} rows selected")
    if not metas:
        raise SystemExit("no rows selected")
    return (pd.concat(metas, ignore_index=True), np.concatenate(aS_all), np.concatenate(aC_all),
            dts, pd.concat(checks, ignore_index=True))


# ----------------------------------------------------------------------------- statistics
class CellBoot:
    """Means over rows, resampled by cell. a: (n, dt, zone)."""

    def __init__(self, cells, aS, aC, nrep, seed=1):
        codes, uniq = pd.factorize(cells)
        self.nc, self.nrep, self.shape = len(uniq), nrep, aS.shape[1:]
        M = sparse.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))),
                              shape=(self.nc, len(codes)))
        flat = lambda a: a.reshape(len(a), -1)
        self.sum = {k: M @ np.nan_to_num(flat(a)) for k, a in (("S", aS), ("C", aC))}
        self.cnt = {k: M @ np.isfinite(flat(a)).astype(float) for k, a in (("S", aS), ("C", aC))}
        rng = np.random.default_rng(seed)
        self.w = np.vstack([np.bincount(rng.integers(0, self.nc, self.nc), minlength=self.nc)
                            for _ in range(nrep)]).astype(float)

    def _mean(self, k, w):
        with np.errstate(invalid="ignore", divide="ignore"):
            return (w @ self.sum[k]) / (w @ self.cnt[k])

    def curves(self):
        one = np.ones((1, self.nc))
        out = {}
        for k in ("S", "C"):
            out[k] = self._mean(k, one)[0].reshape(self.shape)
            out[k + "_reps"] = self._mean(k, self.w).reshape((self.nrep,) + self.shape)
        out["D"] = out["S"] - out["C"]
        out["D_reps"] = out["S_reps"] - out["C_reps"]
        out["nS"] = (one @ self.cnt["S"])[0].reshape(self.shape)
        return out


def model(t, A, tau, C0):
    return A * np.exp(-t / tau) + C0


def fit_curve(dts, d):
    """Fit after the moistening peak (most negative value in 0..12 h)."""
    win = (dts >= 0) & (dts <= 12) & np.isfinite(d)
    if win.sum() < 1:
        return None
    tp = dts[win][np.argmin(d[win])]
    sel = (dts >= tp) & np.isfinite(d)
    if sel.sum() < 5:
        return None
    try:
        p, _ = curve_fit(model, dts[sel] - tp, d[sel], p0=(min(d[sel][0], -0.1), 12, 0),
                         bounds=([-Q["amax"], 0.5, -Q["cmax"]], [0, 200, Q["cmax"]]))
    except Exception:
        return None
    return dict(t_peak=tp, A=p[0], tau=p[1], C=p[2])


def fit_with_ci(dts, d, reps):
    f = fit_curve(dts, d)
    if f is None:
        return dict(t_peak=np.nan, A=np.nan, tau=np.nan, C=np.nan, tau_lo=np.nan, tau_hi=np.nan)
    taus = [g["tau"] for g in (fit_curve(dts, r) for r in reps) if g is not None]
    f["tau_lo"], f["tau_hi"] = (np.percentile(taus, [5, 95]) if len(taus) > 10 else (np.nan, np.nan))
    return f


# ----------------------------------------------------------------------------- figure
def figure(dts, cur, zfits, groups, out, lat_max):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "legend.fontsize": 7,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False,
                         "axes.titlelocation": "left", "pdf.fonttype": 42})
    zi = {z: i for i, z in enumerate(ZONES)}
    sg = Q["sign"]                                      # back to the real sign for display
    q = lambda r: sg * np.nanpercentile(r, [5, 95], axis=0)
    flip = (lambda a: a.invert_yaxis()) if sg > 0 else (lambda a: None)   # moister always up
    fig = plt.figure(figsize=(7.2, 6.6))
    top = fig.add_gridspec(1, 2, wspace=0.32, left=0.09, right=0.98, top=0.95, bottom=0.56)
    bot = fig.add_gridspec(1, 1, left=0.30, right=0.97, top=0.42, bottom=0.08)

    ax = fig.add_subplot(top[0, 0]); k = zi[RING]
    ax.axvspan(-24, -12, color="0.9", zorder=0, lw=0)
    for key, col, ls, mk in (("S", ZCOL[RING], "-", "o"), ("C", "0.4", "--", "s")):
        lo, hi = q(cur[key + "_reps"][:, :, k])
        ax.fill_between(dts, lo, hi, color=col, alpha=0.2, lw=0)
        ax.plot(dts, sg * cur[key][:, k], ls, marker=mk, color=col, ms=2.4, lw=1.2)
    ax.axvline(0, color="0.6", lw=0.6, ls=":"); ax.axhline(0, color="0.6", lw=0.6)
    flip(ax); ax.set_xticks(np.arange(-24, 49, 12)); ax.set_xlim(-26, 50)
    ax.set_xlabel("Hours from storm point (Δt)"); ax.set_ylabel(Q["anom"])
    ax.set_title("0–100 km ring: storm and control")
    ax.legend(handles=[Line2D([], [], color=ZCOL[RING], marker="o", ms=2.4, label="0–100 km, storm"),
                       Line2D([], [], color="0.4", ls="--", marker="s", ms=2.2, label="same place, other day"),
                       Patch(fc="0.9", label="baseline period")], loc="upper right", handlelength=1.8)
    ax.text(0.02, 0.03, "↑ up = moister", transform=ax.transAxes, color="0.45", fontsize=7)
    ax.text(-0.16, 1.02, "a", transform=ax.transAxes, fontweight="bold", fontsize=10)

    ax = fig.add_subplot(top[0, 1])
    for z in ZONES:
        lo, hi = q(cur["D_reps"][:, :, zi[z]])
        ax.fill_between(dts, lo, hi, color=ZCOL[z], alpha=0.12, lw=0)
        ax.plot(dts, sg * cur["D"][:, zi[z]], "o", color=ZCOL[z], ms=2.4, label=ZLAB[z])
        f = zfits.get(z)
        if z in ("footprint", "0_100km", "100_200km") and f is not None and np.isfinite(f["tau"]):
            tt = np.linspace(0, 48 - f["t_peak"], 100)
            ax.plot(tt + f["t_peak"], sg * model(tt, f["A"], f["tau"], f["C"]), "-", color=ZCOL[z], lw=1.1)
    ax.axhline(0, color="0.6", lw=0.6); ax.axvline(0, color="0.6", lw=0.6, ls=":")
    flip(ax); ax.set_xticks(np.arange(-24, 49, 12)); ax.set_xlim(-26, 50)
    ax.set_xlabel("Hours from storm point (Δt)"); ax.set_ylabel(Q["diff"])
    ax.set_title("Storm minus control, by zone")
    ax.legend(loc="upper right", handlelength=0.8, labelspacing=0.25, title="lines: exponential fit",
              title_fontsize=7)
    ax.text(-0.16, 1.02, "b", transform=ax.transAxes, fontweight="bold", fontsize=10)

    ax = fig.add_subplot(bot[0, 0])
    XMAX = 70
    g = groups[groups.kind.isin(["all", "surface", "size", "depth"])].reset_index(drop=True)
    y = np.arange(len(g))[::-1]
    for yi, r in zip(y, g.itertuples()):
        col = "0.15" if r.kind == "all" else ZCOL[RING]
        if np.isfinite(r.tau_lo):
            ax.plot([r.tau_lo, min(r.tau_hi, XMAX)], [yi, yi], "-", color=col, lw=1.4)
            if r.tau_hi > XMAX:
                ax.annotate("", xy=(XMAX, yi), xytext=(XMAX - 1, yi),
                            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.4))
        if np.isfinite(r.tau):
            ax.plot(min(r.tau, XMAX), yi, "o", color=col, ms=5)
            right = min(r.tau_hi, XMAX) if np.isfinite(r.tau_hi) else min(r.tau, XMAX)
            lab = f"{r.tau:.0f} h (n = {r.n_rows})"
            if right + 1 < XMAX - 14:                       # room to the right of the bar
                ax.text(right + 1, yi, lab, va="center", ha="left", fontsize=7, color="0.3")
            else:                                           # otherwise above the marker
                ax.text(min(max(r.tau, 6), XMAX - 6), yi + 0.32, lab, va="bottom", ha="center",
                        fontsize=7, color="0.3")
        else:
            ax.text(1, yi, f"no fit (n = {r.n_rows})", va="center", fontsize=7, color="0.3")
    allt = g.loc[g.kind == "all", "tau"]
    if len(allt) and np.isfinite(allt.iloc[0]):
        ax.axvline(allt.iloc[0], color="0.6", lw=0.6, ls=":")
    ax.set_yticks(y); ax.set_yticklabels(g.label); ax.set_xlim(0, XMAX); ax.set_ylim(-0.6, len(g) - 0.4)
    ax.set_xlabel("E-folding recovery time, 0–100 km ring (h); bars: 90% bootstrap interval")
    ax.set_title(f"Drying time by storm type (|lat| ≤ {lat_max:g}°)")
    ax.text(-0.45, 1.02, "c", transform=ax.transAxes, fontweight="bold", fontsize=10)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"fig_drying_times{Q['suffix']}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    warnings.simplefilter("ignore", RuntimeWarning)       # all-NaN slices in sparse groups
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("files", nargs="+", help="monthly netCDF files (globs allowed)")
    a.add_argument("--out", required=True, help="output folder")
    a.add_argument("--lat-max", type=float, default=30.0, help="use storms with |latitude| <= this (deg)")
    a.add_argument("--nrep", type=int, default=300, help="bootstrap repetitions")
    a.add_argument("--min-rows", type=int, default=50, help="smallest group to fit")
    a.add_argument("--vza-max", type=float, default=65.0,
                   help="largest view zenith angle (deg) for storm and control samples; "
                        "a negative value turns the limit off")
    a.add_argument("--quantity", choices=["bt", "uth"], default="bt",
                   help="clear-sky 6.7 um BT (K) or clear-sky UTH (%%RH); moistening is plotted upwards for both")
    a.add_argument("--allow-nearest", action="store_true",
                   help="accept '(nearest)' satellite guesses (files made from GridSat subsets without "
                        "satid_wv); not for results")
    args = a.parse_args()
    global Q
    Q = QUANT[args.quantity]
    files = sorted({f for p in args.files for f in (glob.glob(p) or [p])})
    os.makedirs(args.out, exist_ok=True)

    vmax = None if args.vza_max < 0 else args.vza_max
    meta, aS, aC, dts, chk = load(files, args.lat_max, args.allow_nearest, vmax)
    zi = {z: i for i, z in enumerate(ZONES)}

    # ---- checks
    rows = [("files", len(files)), ("rows in files", len(chk)),
            ("rows selected", len(meta)), ("cells selected", meta.cell.nunique())]
    rows += [(f"fp_flag {k}", v) for k, v in chk.fp_flag.value_counts().sort_index().items()]
    rows += [(f"wv_platform '{k or 'none'}'", v) for k, v in chk.platform.value_counts().items()]
    rows += [(f"control_shift_days {k}", v) for k, v in chk["shift"].value_counts().sort_index().items()]
    if vmax is not None:
        rows.append((f"matched clear-sky samples removed by vza > {vmax:g} deg",
                     f"{VZA_STATS[1]} of {VZA_STATS[0]} ({100 * VZA_STATS[1] / max(VZA_STATS[0], 1):.1f}%)"))
    if "platform_match" in chk:
        rows.append(("storm/control usable at t0, 0-100 km: same satellite (and view angle within --vza-max)",
                     round(float(chk.platform_match.mean()), 3)))
    pd.DataFrame(rows, columns=["check", "value"]).to_csv(os.path.join(args.out, "checks.csv".replace(".csv", Q["suffix"] + ".csv")), index=False)
    print(pd.DataFrame(rows, columns=["check", "value"]).to_string(index=False))

    # ---- all selected rows: curves and zone fits
    boot = CellBoot(meta.cell.values, aS, aC, args.nrep)
    cur = boot.curves()
    recs = []
    for z, k in zi.items():
        for key in ("S", "C", "D"):
            lo, hi = np.nanpercentile(cur[key + "_reps"][:, :, k], [5, 95], axis=0)
            for j, t in enumerate(dts):
                recs.append(dict(zone=z, dt_hours=t, series={"S": "storm", "C": "control", "D": "storm_minus_control"}[key],
                                 units=Q["unit"], mean=Q["sign"] * cur[key][j, k],
                                 lo5=Q["sign"] * (lo[j] if Q["sign"] > 0 else hi[j]),
                                 hi95=Q["sign"] * (hi[j] if Q["sign"] > 0 else lo[j]),
                                 n_rows=int(cur["nS"][j, k])))
    pd.DataFrame(recs).to_csv(os.path.join(args.out, "curves.csv".replace(".csv", Q["suffix"] + ".csv")), index=False)
    zfits = {z: fit_with_ci(dts, cur["D"][:, k], cur["D_reps"][:, :, k]) for z, k in zi.items()}
    zf = pd.DataFrame(zfits).T
    zf[["A", "C"]] = Q["sign"] * zf[["A", "C"]].astype(float)
    zf["units"] = Q["unit"]
    zf.index.name = "zone"
    zf.to_csv(os.path.join(args.out, "zone_fits.csv".replace(".csv", Q["suffix"] + ".csv")))
    print("\nstorm-minus-control fit by zone (tau in hours, 90% interval):")
    print(zf.round(2).to_string())

    # ---- groups, 0-100 km ring
    lw = meta.land_water_mask.str.lower()
    area, mt = meta.gs_area_km2.values, meta.minTB_feature.values
    a1, a2 = np.nanpercentile(area, [33.3, 66.7]); q1, q2 = np.nanpercentile(mt, [33.3, 66.7])
    G = [("all", "All", np.ones(len(meta), bool))]
    for v in lw.value_counts().index[:2]:
        G.append(("surface", {"water": "Ocean", "land": "Land"}.get(v, v.capitalize()), (lw == v).values))
    G += [("size", f"Small (< {a1/1e3:.0f}k km²)", area < a1), ("size", f"Large (> {a2/1e3:.0f}k km²)", area > a2),
          ("depth", f"Shallow (min IR > {q2:.0f} K)", mt > q2), ("depth", f"Deep (min IR < {q1:.0f} K)", mt < q1)]
    G += [("month", m, (meta.month == m).values) for m in sorted(meta.month.unique())]
    G += [("satellite", p, (meta.platform == p).values) for p in meta.platform.value_counts().index if p]
    out = []
    k = zi[RING]
    for kind, label, sel in G:
        n = int(sel.sum())
        rec = dict(kind=kind, label=label, n_rows=n, n_cells=int(meta.cell[sel].nunique()))
        if n >= args.min_rows:
            c = CellBoot(meta.cell.values[sel], aS[sel][:, :, [k]], aC[sel][:, :, [k]], args.nrep, seed=2).curves()
            f = fit_with_ci(dts, c["D"][:, 0], c["D_reps"][:, :, 0])
            rec.update(peak=float(Q["sign"] * np.nanmin(c["D"][(dts >= 0) & (dts <= 12), 0])), **f)
            rec["A"] = Q["sign"] * rec["A"]; rec["C"] = Q["sign"] * rec["C"]
        else:
            rec.update(peak=np.nan, t_peak=np.nan, A=np.nan, tau=np.nan, C=np.nan, tau_lo=np.nan, tau_hi=np.nan)
        out.append(rec)
    groups = pd.DataFrame(out)
    groups.to_csv(os.path.join(args.out, "group_fits.csv".replace(".csv", Q["suffix"] + ".csv")), index=False)
    print("\n0-100 km ring by group:")
    print(groups[["kind", "label", "n_rows", "n_cells", "peak", "tau", "tau_lo", "tau_hi"]].round(2).to_string(index=False))

    figure(dts, cur, zfits, groups, args.out, args.lat_max)
    print("\nwrote", args.out)


if __name__ == "__main__":
    main()
