"""FIDUCEO UTH definition and the ln(UTH) = a + b*BT regression.

UTH (Lang et al. 2020): the plain vertical mean of relative humidity (over liquid water)
between the heights z(IWV1) and z(IWV2), where the water vapour column integrated
downward from the top of the atmosphere reaches IWV1 (upper bound) and IWV2 (lower bound).
The thresholds depend on viewing angle. Lang (2019) chose them per instrument and angle
as the pair that minimises the RMSD about the regression line (Theil-Sen fit).

Here:
  layers(d)                    -> per-profile heights, cumulative IWV and cumulative RH integral
  uth(L, iwv1, iwv2)           -> UTH (%) for every profile, for scalars or arrays of thresholds
  search(L, bt, iwv1s, iwv2s)  -> RMSD of ln(UTH) about an OLS line for every threshold pair
  fit(uth, bt)                 -> Theil-Sen a, b, RMSD and bias of the fitted UTH
"""
import numpy as np
from scipy import stats

G = 9.80665
RD = 287.05
EPS = 0.621981


def e_sat_liquid(T):
    """Murphy & Koop (2005), over liquid water, Pa."""
    return np.exp(54.842763 - 6763.22 / T - 4.210 * np.log(T) + 0.000367 * T
                  + np.tanh(0.0415 * (T - 218.8))
                  * (53.878 - 1331.22 / T - 9.44523 * np.log(T) + 0.014025 * T))


def layers(d):
    """Half-level heights (m), cumulative IWV from the top (kg m-2) at half levels, and the
    cumulative integral of RH(z) dz from the surface at half levels (RH in %).
    Arrays run top -> bottom, shape (n, nlev+1)."""
    p, ph, t, q = d["p"], d["ph"], d["t"], np.maximum(d["q"], 0)
    n, nlev = t.shape
    tv = t * (1 + (1 / EPS - 1) * q)
    zh = np.zeros((n, nlev + 1))
    zh[:, -1] = d["z0"] / G                                     # surface height
    ph_safe = np.maximum(ph, 1e-3)                              # top half level is 0 Pa
    for k in range(nlev - 1, -1, -1):
        zh[:, k] = zh[:, k + 1] + RD * tv[:, k] / G * np.log(ph_safe[:, k + 1] / ph_safe[:, k])
    dp = np.diff(ph, axis=1)
    iwv = np.concatenate([np.zeros((n, 1)), np.cumsum(q * dp / G, axis=1)], axis=1)
    e = q * p / (EPS + (1 - EPS) * q)
    rh = 100 * e / e_sat_liquid(t)
    dz = zh[:, :-1] - zh[:, 1:]
    crh = np.zeros((n, nlev + 1))                               # integral from the surface
    crh[:, :-1] = np.cumsum((rh * dz)[:, ::-1], axis=1)[:, ::-1]
    return dict(zh=zh, iwv=iwv, crh=crh, rh=rh)


def _z_at(L, thr):
    """Height (m) where cumulative IWV from the top reaches each threshold. thr: (m,)
    -> (n, m). Linear in IWV between half levels."""
    zh, iwv = L["zh"], L["iwv"]
    n = zh.shape[0]
    out = np.empty((n, len(thr)))
    for i in range(n):
        out[i] = np.interp(thr, iwv[i], zh[i])
    return out


def _crh_at(L, z):
    """Cumulative RH integral at heights z (n, m)."""
    zh, crh = L["zh"], L["crh"]
    out = np.empty_like(z)
    for i in range(z.shape[0]):
        out[i] = np.interp(z[i], zh[i, ::-1], crh[i, ::-1])
    return out


def uth(L, iwv1, iwv2):
    """UTH (%) for threshold arrays iwv1 (m1,), iwv2 (m2,) -> (n, m1, m2)."""
    iwv1, iwv2 = np.atleast_1d(iwv1).astype(float), np.atleast_1d(iwv2).astype(float)
    z1, z2 = _z_at(L, iwv1), _z_at(L, iwv2)                      # z1 above z2
    c1, c2 = _crh_at(L, z1), _crh_at(L, z2)
    num = c2[:, None, :] - c1[:, :, None]
    den = z1[:, :, None] - z2[:, None, :]
    with np.errstate(invalid="ignore", divide="ignore"):
        u = np.where(den > 0, -num / den, np.nan)
    return u, z1, z2


def search(L, bt, iwv1s, iwv2s):
    """RMSD of ln(UTH) about an OLS fit on BT, for every threshold pair (m1, m2).
    OLS is used for the search for speed; the final fit is Theil-Sen."""
    u, _, _ = uth(L, iwv1s, iwv2s)
    y = np.log(np.clip(u, 0.01, None))
    ok = np.isfinite(y) & np.isfinite(bt)[:, None, None]
    rm = np.full(y.shape[1:], np.nan)
    for i in range(y.shape[1]):
        for j in range(y.shape[2]):
            m = ok[:, i, j]
            if m.sum() < 50:
                continue
            b, a = np.polyfit(bt[m], y[m, i, j], 1)
            rm[i, j] = np.sqrt(np.mean((y[m, i, j] - (a + b * bt[m])) ** 2))
    return rm


def fit(u, bt, subsample=1500, seed=0):
    """Theil-Sen fit of ln(UTH) on BT. Returns a, b, and statistics of the fitted UTH."""
    m = np.isfinite(u) & np.isfinite(bt) & (u > 0)
    x, y = bt[m], np.log(u[m])
    if len(x) > subsample:                                   # Theil-Sen is O(n^2)
        rng = np.random.default_rng(seed)
        k = rng.choice(len(x), subsample, replace=False)
        b, a, _, _ = stats.theilslopes(y[k], x[k])
    else:
        b, a, _, _ = stats.theilslopes(y, x)
    pred = np.exp(a + b * x)
    res = pred - u[m]
    sel = u[m] <= 80
    return dict(a=a, b=b, n=int(m.sum()),
                rmsd_ln=float(np.sqrt(np.mean((np.log(pred) - y) ** 2))),
                sd_pct=float(np.std(res[sel])), bias_pct=float(np.mean(res[sel])),
                sd_rel=float(np.std(res[sel] / u[m][sel])), bias_rel=float(np.mean(res[sel] / u[m][sel])))
