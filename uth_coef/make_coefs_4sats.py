"""FIDUCEO-style UTH coefficients ln(UTH[%]) = a + b*BT for GridSat-B1 water-vapour channels.

Training: ECMWF 137-level diverse profiles, humidity subset, tropics (|lat| <= 30),
FIDUCEO surface filter (AMSU-B 183+-7 warmer than 183+-1); RTTOV 13.1 clear sky,
emissivity 1, skin T = lowest-level T. UTH = mean RH over liquid between the heights
where IWV from the top reaches IWV1 and IWV2 (Lang et al. 2020). Theil-Sen fit.

Two ways of choosing the layer, both written:
  hirs_layer   IWV1/IWV2 optimised for NOAA-12 HIRS channel 12 at each view angle and
               used for every satellite: one UTH definition for all, matching FIDUCEO
               (our NOAA-12 HIRS fits reproduce FIDUCEO's published HIRS UTH)
  own_layer    IWV1/IWV2 optimised separately for each satellite and view angle

Outputs: uth_coefficients.csv, one FIDUCEO-style XML per satellite and method.
"""
import os, re, sys, time
import numpy as np
import pandas as pd
import simulate as S
import uth_fiduceo as U

COEF_DIR = os.environ.get("RTCOEF_DIR", "rtcoef") + "/"     # unpacked rttov13pred54L coefficient files
SATS = [  # GridSat name, coefficient file, RTTOV channel index (position in file)
    ("Meteosat-3", "rtcoef_meteosat_3_mviri_o3co2.dat", 1),
    ("Meteosat-5", "rtcoef_meteosat_5_mviri_o3co2.dat", 1),
    ("GOES-8", "rtcoef_goes_8_imager_o3co2.dat", 2),
    ("GMS-5", "rtcoef_gms_5_imager_o3co2.dat", 3),
]
REF = ("NOAA-12 HIRS ch12", "rtcoef_noaa_12_hirs_o3co2.dat", 12)
VZA = np.arange(0, 71, 5.0)
IWV1 = np.geomspace(0.002, 0.08, 28)
IWV2 = np.geomspace(0.1, 3.0, 32)


def wavenumber(path, ch):
    rows = []
    with open(path) as f:
        on = False
        for line in f:
            if line.startswith("FILTER_FUNCTIONS"):
                on = True; continue
            if on and re.match(r"^[A-Z_]+\s*$", line):
                break
            if on and not line.strip().startswith("!") and line.strip():
                rows.append(float(line.split()[2]))
    return rows[ch - 1]


def best(L, bt):
    rm = U.search(L, bt, IWV1, IWV2)
    i, j = np.unravel_index(np.nanargmin(rm), rm.shape)
    edge = i in (0, len(IWV1) - 1) or j in (0, len(IWV2) - 1)
    return IWV1[i], IWV2[j], edge


def fit_row(L, bt, i1, i2):
    u, z1, z2 = U.uth(L, i1, i2)
    f = U.fit(u[:, 0, 0], bt, subsample=10 ** 9)
    f.update(z_top_km=float(np.nanmedian(z1[:, 0]) / 1e3), z_bot_km=float(np.nanmedian(z2[:, 0]) / 1e3),
             uth_median=float(np.nanmedian(u[:, 0, 0])))
    return f


def write_xml(path, df):
    a = " ".join(f"{v:.6e}" for v in df.a.values - np.log(100))      # FIDUCEO files are for UTH as a fraction
    b = " ".join(f"{v:.6e}" for v in df.b.values)
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n<!-- ln(UTH) = a + b*BT, UTH as a fraction; columns are view zenith angles '
                + ", ".join(f"{v:g}" for v in df.vza.values) + ' deg (nadir first) -->\n'
                '<arts format="ascii" version="1">\n<Matrix nrows="2" ncols="%d">\n%s\n%s\n</Matrix>\n</arts>\n'
                % (len(df), b, a))


def main(out="results"):
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    d = S.load_profiles(os.environ.get("PROFILES_Q", "q_subset.npz"), os.path.join(os.environ.get("PROFILES137_DIR", "profiles137"), "readsaf137.f90"))
    C0 = S.RTTOV + "/rtcoef_rttov13/rttov13pred54L/"
    mw = S.simulate(C0 + "rtcoef_noaa_15_amsub.dat", [3, 5], d, [0.0], 0.6, ozone=False)[:, 0, :]
    keep = mw[:, 1] > mw[:, 0]
    d = {k: v[keep] for k, v in d.items()}
    L = U.layers(d)
    print(f"{keep.sum()} training profiles ({(~keep).sum()} removed by the surface filter)")

    # reference layer from NOAA-12 HIRS channel 12
    bt_ref = S.simulate(COEF_DIR + REF[1], [REF[2]], d, list(VZA), 1.0)[:, :, 0]
    ref_layer = [best(L, bt_ref[:, k]) for k in range(len(VZA))]
    rows = []
    for k, v in enumerate(VZA):
        i1, i2, edge = ref_layer[k]
        rows.append(dict(platform=REF[0], method="own_layer", vza=v, iwv1=i1, iwv2=i2, grid_edge=edge,
                         **fit_row(L, bt_ref[:, k], i1, i2)))

    for name, coef, ch in SATS:
        wn = wavenumber(COEF_DIR + coef, ch)
        bt = S.simulate(COEF_DIR + coef, [ch], d, list(VZA), 1.0)[:, :, 0]
        print(f"{name}: channel {ch}, {wn:.1f} cm-1 ({1e4 / wn:.2f} um), nadir BT median {np.nanmedian(bt[:, 0]):.1f} K")
        np.save(os.path.join(out, f"bt_{name}.npy"), bt)
        for k, v in enumerate(VZA):
            i1, i2, edge = ref_layer[k]
            rows.append(dict(platform=name, wavenumber=wn, method="hirs_layer", vza=v, iwv1=i1, iwv2=i2,
                             grid_edge=edge, **fit_row(L, bt[:, k], i1, i2)))
            o1, o2, oedge = best(L, bt[:, k])
            rows.append(dict(platform=name, wavenumber=wn, method="own_layer", vza=v, iwv1=o1, iwv2=o2,
                             grid_edge=oedge, **fit_row(L, bt[:, k], o1, o2)))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(out, "uth_coefficients.csv"), index=False, float_format="%.6g")
    for (p, m), g in df[df.platform != REF[0]].groupby(["platform", "method"]):
        write_xml(os.path.join(out, f"regr_params_{p.lower().replace('-', '')}_{m}.xml"), g.sort_values("vza"))
    np.save(os.path.join(out, "bt_ref_noaa12_hirs.npy"), bt_ref)
    print(f"done in {time.time() - t0:.0f} s")
    return df


if __name__ == "__main__":
    main(*sys.argv[1:])
