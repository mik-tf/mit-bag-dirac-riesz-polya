"""Draws riesz_gap.pdf: the scaled gap between the Weyl term and the first Riesz mean.

Floating point illustration only; no statement in the paper rests on it.
Usage: python3 riesz_gap.py   (writes riesz_gap.pdf and riesz_gap.png beside this file)
"""
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.special import jv

KMAX = 120.0


def roots(ball):
    """Positive roots below KMAX of J_{kap-1/2}^2 = J_{kap+1/2}^2, with multiplicities."""
    val, mult = [], []
    kap = 1.0 if ball else 0.5
    while kap < KMAX:
        def f(x):
            return jv(kap - 0.5, x) ** 2 - jv(kap + 0.5, x) ** 2
        xs = np.append(np.arange(kap, KMAX, 0.1), KMAX)
        ys = f(xs)
        for i in np.nonzero(ys[:-1] * ys[1:] < 0)[0]:
            val.append(brentq(f, xs[i], xs[i + 1], xtol=1e-12))
            mult.append(2 * kap if ball else 1)
        kap += 1
    return np.array(val), np.array(mult)


fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.7))
ks = np.linspace(5.0, KMAX, 4000)
panels = (
    (axes[0], False, ks ** 3 / 12, ks, 1 / 12, r"disk: $(W_1-R_1)/k$", r"$1/12$"),
    (axes[1], True, ks ** 4 / (9 * np.pi), ks ** 2, 1 / (3 * np.pi),
     r"ball: $(W_1-R_1)/k^2$", r"$1/(3\pi)$"),
)
for ax, ball, weyl, scale, limit, title, label in panels:
    lam, m = roots(ball)
    riesz = np.array([np.sum(m * np.clip(k - lam, 0, None)) for k in ks])
    y = (weyl - riesz) / scale
    ax.plot(ks, y, color="C0", lw=0.8)
    ax.axhline(limit, color="black", lw=0.9, ls="--", label=label)
    ax.set_title(title, fontsize=10)
    ax.set_xlabel(r"$k$")
    lo, hi = min(y.min(), limit), max(y.max(), limit)
    ax.set_ylim(min(lo, 0) - 0.05 * (hi - lo), hi + 0.3 * (hi - lo))
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    print("disk" if not ball else "ball", "roots", len(lam), "min", y.min(), "max", y.max(),
          "mean over k>100", y[ks > 100].mean(), "limit", limit)
fig.tight_layout()
here = pathlib.Path(__file__).resolve().parent
fig.savefig(here / "riesz_gap.pdf", metadata={"CreationDate": None})
fig.savefig(here / "riesz_gap.png", dpi=200)
