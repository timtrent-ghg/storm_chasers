"""Shared settings and helpers for the Himawari AHI layered-RH feasibility test.

Profiles: NWP SAF ECMWF 137-level diverse profiles (humidity-sampled subset), read with
../uth_coef/simulate.py. Paths come from the same environment variables as uth_coef:
  RTTOV_DIR        RTTOV 13 installation (wrapper/ and lib/ inside)
  PROFILES_Q       q_subset.npz (or the .atm file)
  PROFILES137_DIR  folder holding readsaf137.f90
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "uth_coef"))
import simulate as S  # noqa: E402  (also puts pyrttov on the path)

RTTOV_DIR = os.environ.get("RTTOV_DIR", "rttov131")
COEF = os.environ.get("AHI_COEF", os.path.join(
    RTTOV_DIR, "rtcoef_rttov13", "rttov13pred54L", "rtcoef_himawari_9_ahi_o3co2.dat"))
WORK = os.environ.get("TYPHOON_RI_WORK", os.path.join(HERE, "work"))
FIGS = os.path.join(HERE, "figures")

BANDS = [8, 9, 10, 13]                    # 6.2, 6.9, 7.3 and 10.4 um
VZA = [0, 10, 20, 30, 40, 50, 60]         # viewing zenith angles (deg)
LAT_MAX = 35.0
LAYERS = [(150, 300), (300, 450), (450, 600), (600, 900)]   # hPa; the last is low confidence
LOW_CONFIDENCE = [False, False, False, True]
EPS = 0.621981


def load():
    """Profiles within +-LAT_MAX, as a dict (see uth_coef/simulate.load_profiles)."""
    f90 = os.path.join(os.environ.get("PROFILES137_DIR", "profiles137"), "readsaf137.f90")
    return S.load_profiles(os.environ.get("PROFILES_Q", "q_subset.npz"), f90, lat_max=LAT_MAX)


def rh_liquid(d):
    """Relative humidity over liquid water (%) on the 137 full levels."""
    e = d["q"] * d["p"] / (EPS + (1 - EPS) * d["q"])
    return 100.0 * e / S.e_sat_liquid(d["t"])


def layer_rh(d, layers=LAYERS):
    """Pressure-weighted mean RH (%) in each layer: array (nprof, nlayer)."""
    rh = rh_liquid(d)
    dp = np.diff(d["ph"], axis=1)
    cols = []
    for lo, hi in layers:
        w = dp * ((d["p"] >= lo * 100) & (d["p"] < hi * 100))
        with np.errstate(invalid="ignore"):
            cols.append((rh * w).sum(1) / w.sum(1))
    return np.column_stack(cols)


def sea_mask(d, y):
    """Sea profiles with surface pressure above 950 hPa and all layers defined."""
    return (d["lsm"] < 0.5) & (d["psurf"] > 950e2) & np.all(np.isfinite(y), 1)
