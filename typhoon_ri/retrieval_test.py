"""Step 2: train and test an ARPIA-type layered RH retrieval on the simulated AHI data.

For each layer: additive penalized cubic splines of the standardized brightness
temperatures for the mean, and a second additive model for ln(residual^2) for the
spread (a Gaussian GAMLSS in the sense of Brogniez et al. 2016). Brightness
temperatures are standardized for each viewing angle (Sivira et al. 2015).

Settings: 0.3 K Gaussian noise (assumption), 10 noisy copies of each profile,
layer RH capped at 100 %, retrievals clipped to 0-100 %, 2/3 of profiles for
training and 1/3 for testing (split by profile).

Writes work/retrieval_test.npz and prints the results table.
Run:  python retrieval_test.py
"""
import os

import numpy as np
from sklearn.linear_model import RidgeCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer

import common as C

NOISE = 0.3
NCOPY = 10
CHANS = [0, 1, 2, 3]            # indices into C.BANDS
SEED = 1


def model():
    return make_pipeline(SplineTransformer(n_knots=8, degree=3),
                         RidgeCV(alphas=np.logspace(-4, 3, 15)))


def main():
    z = np.load(os.path.join(C.WORK, "ahi_sim.npz"))
    ok = z["ok"]
    bt = z["bt"][ok]
    y_raw = z["y"][ok]
    y = np.minimum(y_raw, 100.0)
    print(ok.sum(), "profiles; layer values capped at 100 %:", int((y_raw > 100).sum()))
    rng = np.random.default_rng(SEED)
    n = len(y)
    idx = rng.permutation(n)
    tr, te = idx[:2 * n // 3], idx[2 * n // 3:]

    def build(ids):
        X, yy, a = [], [], []
        for ia in range(len(C.VZA)):
            b = bt[ids][:, ia, CHANS]
            for _ in range(NCOPY):
                X.append(b + rng.normal(0, NOISE, b.shape))
                yy.append(y[ids])
                a.append(np.full(len(ids), ia))
        return np.vstack(X), np.vstack(yy), np.concatenate(a)

    def standardise(X, a, stats=None):
        if stats is None:
            stats = {ia: (X[a == ia].mean(0), X[a == ia].std(0)) for ia in np.unique(a)}
        Xs = X.copy()
        for ia, (m, s) in stats.items():
            Xs[a == ia] = (X[a == ia] - m) / s
        return Xs, stats

    Xtr, ytr, atr = build(tr)
    Xte, yte, ate = build(te)
    Xtr, st = standardise(Xtr, atr)
    Xte, _ = standardise(Xte, ate, st)
    half = rng.random(len(Xtr)) < 0.5     # honest residuals for the spread model
    nl = len(C.LAYERS)
    mu = np.zeros((len(Xte), nl))
    sig = np.zeros((len(Xte), nl))
    print(f"{'layer (hPa)':>18} {'bias':>6} {'SD':>6} {'R':>5} {'SD true':>8} {'in 1sig':>8}")
    for k, (lo, hi) in enumerate(C.LAYERS):
        m = model().fit(Xtr[half], ytr[half, k])
        r2 = (ytr[~half, k] - m.predict(Xtr[~half])) ** 2
        s = model().fit(Xtr[~half], np.log(r2 + 1e-6))
        m = model().fit(Xtr, ytr[:, k])
        mu[:, k] = np.clip(m.predict(Xte), 0, 100)
        sig[:, k] = np.sqrt(np.exp(s.predict(Xte) + 1.27))   # E[ln chi2_1] = -1.27
        err = mu[:, k] - yte[:, k]
        flag = " (low confidence)" if C.LOW_CONFIDENCE[k] else ""
        print(f"{lo:>8}-{hi:<9} {err.mean():6.2f} {err.std():6.2f} "
              f"{np.corrcoef(mu[:, k], yte[:, k])[0, 1]:5.2f} {yte[:, k].std():8.2f} "
              f"{np.mean(np.abs(err) < sig[:, k]):8.2f}{flag}")
    f = os.path.join(C.WORK, "retrieval_test.npz")
    np.savez(f, mu=mu, sig=sig, ytrue=yte, vza_index=ate, ncopy=NCOPY, y_ok=y)
    print("wrote", f)


if __name__ == "__main__":
    main()
