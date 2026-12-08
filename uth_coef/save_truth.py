"""Save the training UTH for every threshold pair, for the figures."""
import os, numpy as np, simulate as S, uth_fiduceo as U, make_coefs_all as M, sys
lat_max = float(sys.argv[2]) if len(sys.argv) > 2 else 60.0
d = S.load_profiles(os.environ.get("PROFILES_Q", "q_subset.npz"), os.path.join(os.environ.get("PROFILES137_DIR", "profiles137"), "readsaf137.f90"), lat_max=lat_max)
mw = S.simulate(S.RTTOV + "/rtcoef_rttov13/rttov13pred54L/rtcoef_noaa_15_amsub.dat", [3, 5], d, [0.0], 0.6, ozone=False)[:, 0, :]
keep = mw[:, 1] > mw[:, 0]; d = {k: v[keep] for k, v in d.items()}
UT, _, _ = U.uth(U.layers(d), M.IWV1, M.IWV2)
np.savez_compressed(sys.argv[1] + "/uth_truth.npz", uth=UT.astype(np.float32), lat=d["lat"], iwv1=M.IWV1, iwv2=M.IWV2)
print(UT.shape)
