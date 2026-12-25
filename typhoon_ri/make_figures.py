"""Step 3: Figure C (layers and weighting functions) and Figure D (retrieval test).

Reads work/ahi_sim.npz and work/retrieval_test.npz; writes figures/ahi_figureC_layers.png
and figures/ahi_layer_rh_test.png.
Run:  python make_figures.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import common as C  # noqa: E402

plt.rcParams.update({"font.size": 8, "axes.labelsize": 9, "axes.titlesize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "savefig.dpi": 300})
COLS = {8: "#1b6ca8", 9: "#d1495b", 10: "#2e933c"}
PM = [np.sqrt(lo * hi) for lo, hi in C.LAYERS]
LAB = [f"{lo}\u2013{hi}" for lo, hi in C.LAYERS]


def logp(ax, ticks, top=100):
    ax.set_yscale("log")
    ax.set_ylim(1000, top)
    ax.set_yticks(ticks)
    ax.set_yticklabels(ticks)
    ax.minorticks_off()


def figure_c(z, y):
    pg, wf, rh = z["pg"], z["wf"], z["rh_pg"]
    m, s = np.nanmean(rh, 0), np.nanstd(rh, 0)
    fig, (ax, aw) = plt.subplots(1, 2, figsize=(4.2, 4.0), sharey=True,
                                 gridspec_kw=dict(width_ratios=[3, 1], wspace=0.05))
    ax.fill_betweenx(pg, np.clip(m - s, 0, None), m + s, color="0.85", lw=0)
    ax.plot(m, pg, color="k", lw=1.2)
    bp = ax.boxplot([y[:, k] for k in range(len(C.LAYERS))], positions=PM, orientation="horizontal",
                    widths=[0.11 * p for p in PM], manage_ticks=False, whis=(5, 95), showfliers=False,
                    patch_artist=True, boxprops=dict(facecolor="white", lw=0.9),
                    medianprops=dict(color="k", lw=2), whiskerprops=dict(ls="--", lw=0.8),
                    capprops=dict(lw=0.8))
    for k, low in enumerate(C.LOW_CONFIDENCE):
        if low:
            bp["boxes"][k].set_hatch("////")
            bp["boxes"][k].set_edgecolor("0.45")
    ax.text(103, 620, "hatched: low confidence", color="0.35", ha="right", va="bottom", fontsize=7)
    logp(ax, [100, 150, 200, 300, 450, 600, 900])
    ax.set_xlim(0, 105)
    ax.set_xlabel("Relative humidity (%)")
    ax.set_ylabel("Pressure (hPa)")
    k5 = np.ones(7) / 7
    for c, b in enumerate([8, 9, 10]):
        w = np.convolve(wf[c], k5, mode="same")
        w = w / w.max()
        aw.plot(w, pg, color=COLS[b], lw=1.4)
        aw.text(1.04, pg[np.argmax(w)], f"B{b}", color=COLS[b], va="center", fontsize=7)
    aw.set_xlim(0, 1.3)
    aw.set_xticks([0, 1])
    aw.set_xlabel("Weighting\nfunction")
    aw.tick_params(axis="y", left=False)
    f = os.path.join(C.FIGS, "ahi_figureC_layers.png")
    fig.savefig(f, bbox_inches="tight")
    print("wrote", f)


def figure_d(r):
    mu, sig, yt, ate, ncopy = r["mu"], r["sig"], r["ytrue"], r["vza_index"], int(r["ncopy"])
    err = mu - yt
    sd, sd_true = err.std(0), yt.std(0)
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=[1, 1.1, 1]))
    ax = axs[0]
    ax.plot(sd_true, PM, "o-", color="0.6", lw=1.2, ms=4)
    ax.plot(sd, PM, "o-", color="k", lw=1.5, ms=4)
    ax.text(sd_true[0] - 1, 180, "spread of true RH\n(no skill)", color="0.45", ha="center", va="bottom")
    ax.text(sd[1] + 1.5, PM[1], "retrieval\nerror", va="center")
    ax.set_yscale("log")
    ax.set_ylim(1000, 130)
    ax.set_yticks(PM)
    ax.set_yticklabels(LAB)
    ax.minorticks_off()
    ax.set_xlim(0, 35)
    ax.set_xlabel("Standard deviation (%RH)")
    ax.set_ylabel("Layer (hPa)")
    ax.set_title("Error by layer")
    ax = axs[1]
    k = 2
    ax.hexbin(yt[:, k], mu[:, k], gridsize=35, cmap="Greys", mincnt=1, bins="log", extent=(0, 100, 0, 100))
    ax.plot([0, 100], [0, 100], color="#d1495b", lw=1)
    R = np.corrcoef(mu[:, k], yt[:, k])[0, 1]
    ax.text(0.04, 0.96, f"{LAB[k]} hPa\nR = {R:.2f}\nSD = {sd[k]:.1f} %RH", transform=ax.transAxes, va="top")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_xlabel("True layer RH (%)")
    ax.set_ylabel("Retrieved layer RH (%)")
    ax.set_title("Mid-level layer")
    ax = axs[2]
    nad = np.where(ate == 0)[0]
    nprof = len(nad) // ncopy
    mus, sgs, yts = mu[nad][:nprof], sig[nad][:nprof], yt[nad][:nprof]   # first noisy copy
    sel = np.where((yts[:, 0] > 45) & (yts[:, 2] < 25))[0]               # moist above dry
    j = sel[len(sel) // 2]
    for kk, (lo, hi) in enumerate(C.LAYERS):
        ax.plot([yts[j, kk]] * 2, [lo, hi], color="0.55", lw=3, solid_capstyle="butt")
    ax.errorbar(mus[j], PM, xerr=sgs[j], fmt="o", color="k", ms=4, capsize=2, lw=1)
    ax.text(0.97, 0.995, "grey: true layer RH\nblack: retrieved \u00b1 1\u03c3",
            transform=ax.transAxes, ha="right", va="top")
    logp(ax, [150, 300, 450, 600, 900])
    ax.set_xlim(0, 100)
    ax.set_xlabel("Relative humidity (%)")
    ax.set_ylabel("Pressure (hPa)")
    ax.set_title("Moist above dry, nadir")
    for a, L in zip(axs, "abc"):
        a.text(-0.18, 1.02, L, transform=a.transAxes, fontweight="bold", fontsize=9)
    fig.tight_layout()
    f = os.path.join(C.FIGS, "ahi_layer_rh_test.png")
    fig.savefig(f)
    print("wrote", f)


def main():
    os.makedirs(C.FIGS, exist_ok=True)
    z = np.load(os.path.join(C.WORK, "ahi_sim.npz"))
    r = np.load(os.path.join(C.WORK, "retrieval_test.npz"))
    figure_c(z, r["y_ok"])
    figure_d(r)


if __name__ == "__main__":
    main()
