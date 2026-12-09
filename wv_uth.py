"""Upper-tropospheric humidity (UTH) from GridSat irwvp, FIDUCEO method.

Each clear-sky 6.7 um pixel is converted with the coefficients of the satellite that
supplied it (GridSat satid_wv) at that pixel's view zenith angle:

    UTH [%] = exp(a(sat, vza) + b(sat, vza) * BT)

a and b come from uth_coef/ (RTTOV 13.1, ECMWF 137-level profiles, FIDUCEO UTH
definition; see uth_coef/METHOD.md) and are interpolated linearly in view angle
between the 5-degree table points. Pixels beyond the table (VZA > 70 deg), from a
satellite missing from the table, or with no 6.7 um value get NaN.

Settings (environment variables, so every pipeline step uses the same ones):
  STORM_UTH_COEFS      coefficient CSV (default: uth_coef/uth_coefficients_lat60.csv)
  STORM_UTH_METHOD     hirs_layer (default) or own_layer
  STORM_UTH_REFERENCE  sensor whose coefficients are used for every satellite (default
                       NOAA-14, HIRS channel 12), or "native" to use each satellite's own
                       channel. GridSat irwvp is intercalibrated towards HIRS channel 12:
                       in September 1995 clear-sky BTs are continuous across satellite
                       boundaries, and native GMS-5 coefficients give a median UTH of 109 %
                       near storms, against 51 % with NOAA-14 (uth_coef/METHOD.md).
  STORM_UTH_MAX        UTH (%) above which a value is set to NaN (default 200). Values
                       between 100 and 200 % occur near storms (thin cirrus that passes the
                       clear-sky test) and are kept; values far above are cloud or bad
                       6.7 um pixels (200 % is a clear-sky BT of about 227 K at nadir).
"""
import os
import re
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_COEFS = os.path.join(HERE, "uth_coef", "uth_coefficients_lat60.csv")
VZA_MAX_TABLE = 70.0
DEFAULT_UTH_MAX = 200.0            # %; larger values are cloud or bad pixels -> NaN
DEFAULT_REFERENCE = "NOAA-14"      # afternoon HIRS/2 in 1995; check for other years
_cache = {}


def settings():
    return dict(uth_max=float(os.environ.get("STORM_UTH_MAX", DEFAULT_UTH_MAX)),
                coefs=os.environ.get("STORM_UTH_COEFS", DEFAULT_COEFS),
                method=os.environ.get("STORM_UTH_METHOD", "hirs_layer"),
                reference=_ref(os.environ.get("STORM_UTH_REFERENCE", DEFAULT_REFERENCE)))


def _ref(v):
    v = (v or "").strip()
    return "" if v.lower() in ("", "native", "none") else v


def describe():
    s = settings()
    ref = f"; coefficients of {s['reference']} used for every satellite" if s["reference"] else \
        "; coefficients of the satellite that supplied each pixel"
    return (f"UTH (%RH over liquid, FIDUCEO definition) = exp(a + b*irwvp), a and b by satellite and view "
            f"zenith angle from {os.path.basename(s['coefs'])}, layer method {s['method']}{ref}; "
            f"values above {s['uth_max']:g} % set to missing (cloud or bad pixels)")


def norm(name):
    """Compare satellite names loosely: 'Meteosat-5', 'METEOSAT 5', 'MET-5' all -> 'METEOSAT5'."""
    n = re.sub(r"\(nearest\)", "", str(name), flags=re.I)
    n = re.sub(r"[^A-Z0-9]", "", n.upper())
    n = re.sub(r"^MET(?!EOSAT)(\d)", r"METEOSAT\1", n)
    n = re.sub(r"^MSG(\d)", lambda m: f"METEOSAT{int(m.group(1)) + 7}", n)
    n = re.sub(r"^MTSAT1$", "MTSAT1R", n)
    return n


def table():
    s = settings()
    key = (s["coefs"], s["method"], s["reference"])
    if key not in _cache:
        df = pd.read_csv(s["coefs"])
        df = df[df.method == s["method"]]
        out = {}
        for sensor, g in df.groupby("sensor"):
            g = g.sort_values("vza")
            out[norm(sensor)] = (g.vza.values.astype(float), g.a.values.astype(float), g.b.values.astype(float))
        _cache[key] = out
    return _cache[key]


def coefficients(name, vza):
    """a, b arrays for one satellite at view angles vza (deg); NaN where unavailable."""
    t = table()
    ref = settings()["reference"]
    k = norm(ref) if ref else norm(name)
    vza = np.asarray(vza, float)
    if k not in t or ("(nearest)" in str(name) and not ref):   # guessed platform: no satellite-specific UTH
        return np.full(vza.shape, np.nan), np.full(vza.shape, np.nan)
    v, a, b = t[k]
    ok = (vza >= 0) & (vza <= VZA_MAX_TABLE)
    return np.where(ok, np.interp(vza, v, a), np.nan), np.where(ok, np.interp(vza, v, b), np.nan)


def uth_values(bt, sat, lat, lon, names, geo, vza_fn):
    """UTH (%) for pixel values. sat: platform index per pixel (-1 none); vza_fn as
    storm_wv_pipeline.pixel_vza. Returns float32 array, NaN where not computable."""
    out = np.full(np.shape(bt), np.nan, np.float32)
    umax = settings()["uth_max"]
    for i in np.unique(sat[sat >= 0]):
        m = (sat == i) & np.isfinite(bt)
        if not m.any():
            continue
        vz = vza_fn(sat[m], lat[m], lon[m], geo)
        a, b = coefficients(names[i], vz)
        with np.errstate(over="ignore"):
            u = np.exp(a + b * bt[m])
        out[m] = np.where(u <= umax, u, np.nan).astype(np.float32)
    return out


def uth_grid(wv, sat, names, geo, lat1d, lon1d, vza_fn):
    """UTH (%) on the GridSat grid. wv, sat: (nlat, nlon); lat1d, lon1d: axes."""
    LAT, LON = np.meshgrid(lat1d, lon1d, indexing="ij")
    return uth_values(wv.ravel(), sat.ravel(), LAT.ravel(), LON.ravel(), names, geo, vza_fn).reshape(wv.shape)


def missing(names):
    """Satellite names (from a GridSat file) that have no coefficients."""
    t = table()
    ref = settings()["reference"]
    if ref:
        return [] if norm(ref) in t else [ref]
    return [n for n in names if norm(n) not in t or "(nearest)" in n]
