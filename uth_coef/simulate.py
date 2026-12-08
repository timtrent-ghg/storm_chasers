"""Clear-sky brightness temperatures with RTTOV 13 for the ECMWF 137-level profiles.

Follows the FIDUCEO UTH set-up (Lang et al. 2020; Lang 2019 MSc thesis):
  * tropical profiles (|lat| <= 30) of the humidity-sampled subset (2812 profiles)
  * skin temperature = lowest-level air temperature
  * surface emissivity 1 for infrared channels, 0.6 for microwave
  * clear sky; O2/N2 fixed; ozone from the profile where the coefficient file has it

Usage (as a module):
  bt = simulate(coef_file, channels, prof, angles, emis)   # -> (nprof, nang, nchan)
"""
import os
import sys
import numpy as np

RTTOV = os.environ.get("RTTOV_DIR", "rttov131")
sys.path[:0] = [os.path.join(RTTOV, "wrapper"), os.path.join(RTTOV, "lib")]
import pyrttov  # noqa: E402

import read137  # noqa: E402

EPS = 0.621981


def e_sat_liquid(T):
    """Saturation vapour pressure over liquid water (Pa), Murphy & Koop (2005) eq. 10."""
    return np.exp(54.842763 - 6763.22 / T - 4.210 * np.log(T) + 0.000367 * T
                  + np.tanh(0.0415 * (T - 218.8))
                  * (53.878 - 1331.22 / T - 9.44523 * np.log(T) + 0.014025 * T))


def load_profiles(atm, f90, lat_max=30.0):
    d = read137.read_atm(atm) if atm.endswith(".atm") else dict(np.load(atm))   # .atm file or a saved .npz
    aam, bbm = read137.ab_coefs(f90)
    keep = np.abs(d["lat"]) <= lat_max
    d = {k: v[keep] for k, v in d.items()}
    d["p"], d["ph"] = read137.pressures(d, aam, bbm)     # Pa, top -> bottom
    d["psurf"] = np.exp(d["lnpsurf"])
    e2m = e_sat_liquid(d["td2m"])
    d["q2m"] = EPS * e2m / (d["psurf"] - (1 - EPS) * e2m)
    return d


def simulate(coef_file, channels, d, angles, emis, ozone=True, chunk=1000):
    n, nlev = d["t"].shape
    channels = list(channels)
    out = np.full((n, len(angles), len(channels)), np.nan)
    r = pyrttov.Rttov()
    r.FileCoef = coef_file
    r.Options.AddInterp = True
    r.Options.ApplyRegLimits = True          # clamp to the coefficient training limits
    r.Options.OzoneData = bool(ozone)
    r.Options.VerboseWrapper = False
    r.Options.Verbose = False
    r.loadInst(channels)
    for ia, ang in enumerate(angles):
        for s in range(0, n, chunk):
            idx = np.arange(s, min(n, s + chunk))
            m = len(idx)
            pr = pyrttov.Profiles(m, nlev)
            pr.GasUnits = 1                                      # kg/kg over moist air
            pr.P = d["p"][idx] / 100.0                           # hPa
            pr.T = d["t"][idx].astype(np.float64)
            pr.Q = np.maximum(d["q"][idx], 1e-9).astype(np.float64)
            if ozone:
                pr.O3 = np.maximum(d["o3"][idx], 1e-12).astype(np.float64)
            pr.Angles = np.tile([ang, 0.0, 0.0, 0.0], (m, 1)).astype(np.float64)
            pr.S2m = np.column_stack([d["psurf"][idx] / 100.0, d["t2m"][idx], d["q2m"][idx],
                                      d["u10"][idx], d["v10"][idx], np.full(m, 1.0e5)]).astype(np.float64)
            tskin = d["t"][idx, -1]                              # FIDUCEO: Tskin = lowest-level T
            pr.Skin = np.column_stack([tskin, np.full(m, 35.0), np.zeros(m), np.zeros(m),
                                       np.tile([3.0, 5.0, 15.0, 0.1, 0.3], (m, 1))]).astype(np.float64)
            pr.SurfType = np.tile([1, 0], (m, 1)).astype(np.int32)   # sea; emissivity is prescribed
            pr.SurfGeom = np.column_stack([d["lat"][idx], d["lon"][idx], np.zeros(m)]).astype(np.float64)
            pr.DateTimes = np.column_stack([d["year"][idx], d["month"][idx], d["day"][idx],
                                            np.zeros((m, 3))]).astype(np.int32)
            r.Profiles = pr
            se = np.zeros((4, m, len(channels)))
            se[0] = emis
            se[1:] = 0.0
            r.SurfEmisRefl = se
            r.runDirect()
            out[idx, ia, :] = r.BtRefl
    return out


if __name__ == "__main__":
    import time
    d = load_profiles(os.environ.get("PROFILES_Q", "q_subset.npz"), os.path.join(os.environ.get("PROFILES137_DIR", "profiles137"), "readsaf137.f90"))
    print(len(d["t"]), "tropical profiles")
    t = time.time()
    coef = os.path.join(RTTOV, "rtcoef_rttov13/rttov13pred54L/rtcoef_noaa_19_hirs_o3.dat")
    bt = simulate(coef, [12], d, [0.0, 60.0], 1.0)
    print("HIRS ch12 nadir BT percentiles", np.nanpercentile(bt[:, 0, 0], [1, 50, 99]).round(1),
          "| 60 deg minus nadir median", np.nanmedian(bt[:, 1, 0] - bt[:, 0, 0]).round(2), "K",
          "|", round(time.time() - t, 1), "s")
