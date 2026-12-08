import numpy as np, re, os
import simulate as S, uth_fiduceo as U
d = S.load_profiles(os.environ.get("PROFILES_Q", "q_subset.npz"), os.path.join(os.environ.get("PROFILES137_DIR", "profiles137"), "readsaf137.f90"))
C0 = S.RTTOV + "/rtcoef_rttov13/rttov13pred54L/"; C = os.environ.get("RTCOEF_DIR", "rtcoef") + "/"
mw = S.simulate(C0 + "rtcoef_noaa_15_amsub.dat", [3, 5], d, [0.0], 0.6, ozone=False)[:, 0, :]
d = {k: v[mw[:, 1] > mw[:, 0]] for k, v in d.items()}; L = U.layers(d)
# FIDUCEO HIRS coefficients, columns from swath edge (0) to nadir (27)
t = open(os.environ.get("FIDUCEO_HIRS_XML", "regr_params_hirs.xml")).read()
fb, fa = np.array(re.findall(r"[-0-9.]+e[-+][0-9]+", t), float).reshape(2, 28)
R, h = 6371.0, 833.0
cols = [27, 20, 13, 6, 0]; scan = np.array([(27.5 - k) * 1.8 for k in cols])
vza = np.degrees(np.arcsin((R + h) / R * np.sin(np.radians(scan))))
iwv1s = np.geomspace(0.002, 0.06, 24); iwv2s = np.geomspace(0.15, 2.5, 26)
for coef in ["rtcoef_noaa_12_hirs_o3co2.dat", "rtcoef_noaa_12_hirs-shifted_o3co2.dat"]:
    bt = S.simulate(C + coef, [12], d, list(vza), 1.0)[:, :, 0]
    print("\n" + coef)
    for i, k in enumerate(cols):
        rm = U.search(L, bt[:, i], iwv1s, iwv2s); a1, a2 = np.unravel_index(np.nanargmin(rm), rm.shape)
        u, _, _ = U.uth(L, iwv1s[a1], iwv2s[a2]); f = U.fit(u[:, 0, 0], bt[:, i])
        # same BT -> UTH difference vs FIDUCEO, at 240 K
        ours, theirs = np.exp(f["a"] + f["b"] * 240) , 100 * np.exp(fa[k] + fb[k] * 240)
        print(f"  scan {scan[i]:4.1f} (vza {vza[i]:4.1f}): IWV {iwv1s[a1]:.4f}/{iwv2s[a2]:.3f} | ours a={f['a']-np.log(100):.3f} b={f['b']:.4f} "
              f"| FIDUCEO a={fa[k]:.3f} b={fb[k]:.4f} | UTH@240K ours {ours:.1f}% vs FIDUCEO {theirs:.1f}%")
