"""Step 1: simulate clear-sky AHI brightness temperatures and humidity Jacobians.

Writes work/ahi_sim.npz with
  bt   (nprof, nvza, 4)   bands 8, 9, 10, 13 at VZA 0-60 deg
  y    (nprof, nlayer)    true layer-mean RH (%), not yet capped
  ok   (nprof,)           sea profiles used in the test
  pg, wf                  mean weighting functions of bands 8-10 at nadir on a pressure grid
  rh_pg                   RH profiles of the ok profiles on that grid (for Figure C)

Run:  python simulate_ahi.py
"""
import os

import numpy as np

import common as C  # sets the RTTOV path
import pyrttov  # noqa: E402


def jacobians(d, ids):
    """-dBT/dln(q) per unit ln(p) at nadir for bands 8-10, mean over ids, on a pressure grid."""
    r = pyrttov.Rttov()
    r.FileCoef = C.COEF
    r.Options.AddInterp = True
    r.Options.ApplyRegLimits = True
    r.Options.OzoneData = True
    r.Options.VerboseWrapper = False
    r.Options.Verbose = False
    r.loadInst(C.BANDS)
    out = []
    for s in range(0, len(ids), 500):
        ii = ids[s:s + 500]
        m = len(ii)
        pr = pyrttov.Profiles(m, d["t"].shape[1])
        pr.GasUnits = 1
        pr.P = d["p"][ii] / 100
        pr.T = d["t"][ii].astype(float)
        pr.Q = np.maximum(d["q"][ii], 1e-9).astype(float)
        pr.O3 = np.maximum(d["o3"][ii], 1e-12).astype(float)
        pr.Angles = np.tile([0.0, 0, 0, 0], (m, 1))
        pr.S2m = np.column_stack([d["psurf"][ii] / 100, d["t2m"][ii], d["q2m"][ii],
                                  d["u10"][ii], d["v10"][ii], np.full(m, 1e5)]).astype(float)
        pr.Skin = np.column_stack([d["t"][ii, -1], np.full(m, 35.0), np.zeros(m), np.zeros(m),
                                   np.tile([3.0, 5, 15, 0.1, 0.3], (m, 1))]).astype(float)
        pr.SurfType = np.tile([1, 0], (m, 1)).astype(np.int32)
        pr.SurfGeom = np.column_stack([d["lat"][ii], d["lon"][ii], np.zeros(m)]).astype(float)
        pr.DateTimes = np.column_stack([d["year"][ii], d["month"][ii], d["day"][ii],
                                        np.zeros((m, 3))]).astype(np.int32)
        r.Profiles = pr
        se = np.zeros((4, m, len(C.BANDS)))
        se[0] = 1.0
        r.SurfEmisRefl = se
        r.runK()
        out.append(-np.array(r.QK) * d["q"][ii][:, None, :])
    J = np.concatenate(out)                                   # (n, nband, nlev)
    with np.errstate(divide="ignore"):
        dlnp = np.diff(np.log(d["ph"][ids]), axis=1)
    W = np.nan_to_num(J / dlnp[:, None, :])
    pg = np.exp(np.linspace(np.log(100), np.log(1000), 200))
    wf = np.zeros((3, len(pg)))
    for c in range(3):
        wf[c] = np.mean([np.interp(np.log(pg), np.log(d["p"][i] / 100), W[k, c])
                         for k, i in enumerate(ids)], axis=0)
    return pg, wf


def main():
    d = C.load()
    print(len(d["t"]), f"profiles within +-{C.LAT_MAX} deg")
    bt = C.S.simulate(C.COEF, C.BANDS, d, C.VZA, 1.0)
    y = C.layer_rh(d)
    ok = C.sea_mask(d, y) & np.all(np.isfinite(bt.reshape(len(bt), -1)), 1)
    ids = np.where(ok)[0]
    print(ok.sum(), "sea profiles used")
    pg, wf = jacobians(d, ids)
    rh = C.rh_liquid(d)
    rh_pg = np.array([np.interp(np.log(pg), np.log(d["p"][i] / 100), rh[i]) for i in ids])
    os.makedirs(C.WORK, exist_ok=True)
    f = os.path.join(C.WORK, "ahi_sim.npz")
    np.savez(f, bt=bt, y=y, ok=ok, vza=C.VZA, bands=C.BANDS, pg=pg, wf=wf, rh_pg=rh_pg)
    print("peaks of the mean weighting functions (hPa), bands 8-10:",
          [round(float(pg[np.argmax(w)])) for w in wf])
    print("wrote", f)


if __name__ == "__main__":
    main()
