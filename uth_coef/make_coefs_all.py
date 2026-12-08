"""UTH coefficients ln(UTH[%]) = a + b*BT for every geostationary water-vapour channel
(and the HIRS channel-12 references), FIDUCEO method, training profiles |lat| <= LAT_MAX.

Usage: python3 make_coefs_all.py OUTDIR [LAT_MAX]
Writes OUTDIR/uth_coefficients_all.csv, OUTDIR/bt/<sensor>_ch<k>.npy, OUTDIR/training.npz
"""
import glob, os, re, sys, time
import numpy as np
import pandas as pd
import simulate as S
import uth_fiduceo as U

COEF_DIR = os.environ.get("RTCOEF_DIR", "rtcoef") + "/"     # unpacked rttov13pred54L coefficient files
VZA = np.arange(0, 71, 5.0)
IWV1 = np.geomspace(0.002, 0.08, 28)
IWV2 = np.geomspace(0.1, 6.0, 36)
WV_RANGE = (1350.0, 1650.0)          # cm-1: 6.06-7.41 um
REF_LAYER = "rtcoef_noaa_12_hirs_o3co2.dat"

PATTERNS = [  # (glob, family, GridSat-style name)
    ("rtcoef_meteosat_*_mviri_o3co2.dat", "MVIRI", "Meteosat-{n}"),
    ("rtcoef_msg_*_seviri_o3co2.dat", "SEVIRI", "Meteosat-{m}"),          # MSG-1..4 = Meteosat-8..11
    ("rtcoef_goes_[4-7]_sounder_o3co2.dat", "VAS", "GOES-{n}"),           # GOES-8+ sounders are not in GridSat
    ("rtcoef_goes_*_imager_o3co2.dat", "GOES Imager", "GOES-{n}"),
    ("rtcoef_goes_*_abi_o3co2.dat", "ABI", "GOES-{n}"),
    ("rtcoef_gms_5_imager_o3co2.dat", "VISSR", "GMS-{n}"),
    ("rtcoef_mtsat_*_imager_o3co2.dat", "MTSAT Imager", "MTSAT-{n}"),
    ("rtcoef_himawari_*_ahi_o3co2.dat", "AHI", "Himawari-{n}"),
    ("rtcoef_fy2_*_vissr_o3co2.dat", "FY-2 VISSR", "FY-2{L}"),
    ("rtcoef_insat3_*_imager_o3co2.dat", "INSAT-3 Imager", "INSAT-3 #{n}"),
    ("rtcoef_noaa_*_hirs_o3co2.dat", "HIRS", "NOAA-{n}"),
    ("rtcoef_metop_*_hirs_o3co2.dat", "HIRS", "MetOp-{n}"),
]


def channels(path):
    """[(rttov_index, original_channel, wavenumber)] from FILTER_FUNCTIONS."""
    rows, on = [], False
    for line in open(path):
        if line.startswith("FILTER_FUNCTIONS"):
            on = True
            continue
        if on and re.match(r"^[A-Z_]+\s*$", line):
            break
        if on and line.strip() and not line.strip().startswith("!"):
            p = line.split()
            rows.append((len(rows) + 1, int(p[0]), float(p[2])))
    return rows


def sensors():
    out = []
    for pat, fam, nm in PATTERNS:
        for f in sorted(glob.glob(COEF_DIR + pat)):
            num = int(re.search(r"_(\d+)_", os.path.basename(f)).group(1))
            name = nm.format(n=num, m=num + 7, L=chr(ord("A") + num - 1))
            if name == "MTSAT-1":
                name = "MTSAT-1R"
            ch = [c for c in channels(f) if WV_RANGE[0] <= c[2] <= WV_RANGE[1]]
            if fam == "HIRS":
                ch = [c for c in ch if c[1] == 12]
            if not ch:
                continue
            # one channel per sensor: the one nearest 6.7 um, as GridSat's IRWVP is "near 6.7 um"
            idx, orig, wn = min(ch, key=lambda c: abs(1e4 / c[2] - 6.7))
            out.append(dict(sensor=name, family=fam, file=os.path.basename(f), rttov_ch=idx, orig_ch=orig,
                            wavenumber=wn, wavelength_um=1e4 / wn,
                            other_wv_channels=";".join(f"{c[1]}:{1e4 / c[2]:.2f}um" for c in ch if c[1] != orig)))
    return out


def ols_rmsd(Y, ok, x):
    """RMSD of Y (n, m1, m2) about its OLS line on x, every threshold pair at once."""
    w = ok & np.isfinite(x)[:, None, None]
    n = w.sum(0)
    X = np.where(w, x[:, None, None], 0.0)
    Yw = np.where(w, Y, 0.0)
    mx, my = X.sum(0) / n, Yw.sum(0) / n
    sxx = (np.where(w, (x[:, None, None] - mx) ** 2, 0)).sum(0)
    sxy = (np.where(w, (x[:, None, None] - mx) * (Y - my), 0)).sum(0)
    syy = (np.where(w, (Y - my) ** 2, 0)).sum(0)
    res = (syy - sxy ** 2 / sxx) / n
    return np.sqrt(np.maximum(res, 0)), sxy / sxx


def best(Y, ok, bt):
    rm, _ = ols_rmsd(Y, ok, bt)
    i, j = np.unravel_index(np.nanargmin(rm), rm.shape)
    return i, j, (i in (0, len(IWV1) - 1) or j in (0, len(IWV2) - 1))


def main(out, lat_max=60.0):
    lat_max = float(lat_max)
    os.makedirs(os.path.join(out, "bt"), exist_ok=True)
    t0 = time.time()
    d = S.load_profiles(os.environ.get("PROFILES_Q", "q_subset.npz"), os.path.join(os.environ.get("PROFILES137_DIR", "profiles137"), "readsaf137.f90"), lat_max=lat_max)
    C0 = S.RTTOV + "/rtcoef_rttov13/rttov13pred54L/"
    mw = S.simulate(C0 + "rtcoef_noaa_15_amsub.dat", [3, 5], d, [0.0], 0.6, ozone=False)[:, 0, :]
    keep = mw[:, 1] > mw[:, 0]
    d = {k: v[keep] for k, v in d.items()}
    L = U.layers(d)
    UT, Z1, Z2 = U.uth(L, IWV1, IWV2)                     # (n, m1, m2), thresholds only
    Y = np.log(np.clip(UT, 0.01, None))
    ok = np.isfinite(UT)
    np.savez_compressed(os.path.join(out, "training.npz"), lat=d["lat"], lon=d["lon"], lsm=d["lsm"],
                        iwv1=IWV1, iwv2=IWV2)
    print(f"|lat|<={lat_max:g}: {keep.sum()} training profiles ({(~keep).sum()} removed by the surface filter)",
          flush=True)

    ref = S.simulate(COEF_DIR + REF_LAYER, [12], d, list(VZA), 1.0)[:, :, 0]
    ref_ij = [best(Y, ok, ref[:, k]) for k in range(len(VZA))]
    rows = []
    for s in sensors():
        ts = time.time()
        try:
            bt = S.simulate(COEF_DIR + s["file"], [s["rttov_ch"]], d, list(VZA), 1.0)[:, :, 0]
        except Exception as e:                            # noqa: BLE001
            print("  failed", s["sensor"], s["orig_ch"], e, flush=True)
            continue
        tag = f'{s["sensor"]}_ch{s["orig_ch"]}'
        np.save(os.path.join(out, "bt", tag + ".npy"), bt.astype(np.float32))
        for k, v in enumerate(VZA):
            for method, (i, j, edge) in (("hirs_layer", ref_ij[k]), ("own_layer", best(Y, ok, bt[:, k]))):
                f = U.fit(UT[:, i, j], bt[:, k], subsample=2000)
                rows.append(dict(**s, method=method, vza=v, iwv1=IWV1[i], iwv2=IWV2[j], grid_edge=edge,
                                 z_top_km=float(np.nanmedian(Z1[:, i]) / 1e3),
                                 z_bot_km=float(np.nanmedian(Z2[:, j]) / 1e3),
                                 bt_median=float(np.nanmedian(bt[:, k])), training_lat_max=lat_max, **f))
        print(f'  {tag:22s} {s["wavelength_um"]:.2f} um  nadir BT median {np.nanmedian(bt[:, 0]):.1f} K '
              f'({time.time() - ts:.0f} s)', flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(out, "uth_coefficients_all.csv"), index=False, float_format="%.6g")
    print(f"done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
