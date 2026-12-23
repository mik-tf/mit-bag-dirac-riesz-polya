"""Floating point sanity checks (NOT part of the proof) of Lemma B, Lemma C,
the smooth sums and the square orbit amplitude of the count."""
import numpy as np
from scipy.special import jv
from scipy.optimize import brentq
from scipy.integrate import solve_ivp, quad


def roots(kap, K):
    f = lambda x: jv(kap - .5, x)**2 - jv(kap + .5, x)**2
    x = np.arange(kap, K + .1, .1)
    y = f(x)
    out = [brentq(f, x[i], x[i + 1], xtol=1e-12) for i in np.nonzero(y[:-1] * y[1:] < 0)[0]]
    return [r for r in out if r <= K]


# Lemma B: second root r_1 satisfies (r_1-kappa)^3 > 3.914 kappa
print("Lemma B: min (r_1-kappa)^3/kappa =",
      round(min((roots(k, k + 6 * k**(1 / 3) + 6)[1] - k)**3 / k
                for k in (.5, 1, 1.5, 2, 3, 5, 10, 30, 100, 400, 1000)), 4), "(need > 3.914)")


# Lemma C: J_inf = -(2/pi) int r (1-cos U) dz <= -1/(12 pi) + 0.0158/kappa
def jinf(kap):
    z0 = 1e-6 * kap
    r = lambda z: np.sqrt(z * z + kap * kap)
    F = lambda z, y: [kap / r(z)**2 - 2 * r(z) / z * np.sin(y[0]), r(z) * (1 - np.cos(y[0]))]
    Z = 400 * kap
    s = solve_ivp(F, (z0, Z), [z0 / kap / (1 + 2 * kap), 0], method="LSODA", rtol=1e-10, atol=1e-14)
    return -(2 / np.pi) * (s.y[1, -1] + kap**2 / (16 * Z**2))


for k in (.5, 1, 1.5, 2, 3, 5, 10.5, 30):
    j = jinf(k)
    print(f"Lemma C: kappa={k}: J_inf={j:.6f}  bound={-1 / (12 * np.pi) + .0158 / k:.6f}  ok={j <= -1 / (12 * np.pi) + .0158 / k}")


def f(k, ka):
    D = np.sqrt(k * k - ka * ka)
    return (2 / np.pi) * (k * D / 2 + ka**2 * np.arccosh(k / ka) / 2 - ka * k * np.arccos(ka / k))


wd = wb = -9
for k in np.arange(1, 400, .37):
    a = np.arange(.5, k, 1); b = np.arange(1., k, 1)
    wd = max(wd, abs(f(k, a).sum() - k**3 / 12 + k / 24) / (.0052 * (1 + np.arccosh(k / .1925))))
    wb = max(wb, abs((2 * b * f(k, b)).sum() - k**4 / 9 / np.pi + k * k / 6 / np.pi) / (.04 * k))
print(f"smooth sums: |error|/bound: disk {wd:.3f}, ball {wb:.3f} (need <= 1)")

# Square orbit: windowed Fourier coefficient of E = N - W_0 at omega = 4 sqrt 2,
# against amplitude * k^e * sin(omega k + pi/4) with
# the amplitude found by stationary phase (paper, section on the count).
om = 4 * np.sqrt(2)
c0 = np.sqrt(2 * np.pi / (8 * np.sqrt(2))) / (2 * np.pi)
for ball, K in ((0, 100), (0, 200), (1, 60), (1, 120)):
    ks = np.arange(1., 2 * K) if ball else np.arange(.5, 2 * K)
    rr = [(r, 2 * k if ball else 1) for k in ks for r in roots(k, 2 * K)]
    r = np.array([q[0] for q in rr]); m = np.array([q[1] for q in rr])
    o = np.argsort(r); r = r[o]; cum = np.concatenate([[0], np.cumsum(m[o])])
    x = np.linspace(K, 2 * K, 400001)
    E = cum[np.searchsorted(r, x, side="right")] - (4 * x**3 / 9 / np.pi if ball else x**2 / 4)
    chi = np.sin(np.pi * (x / K - 1))**4
    e = 1.5 if ball else .5
    amp = c0 * (np.sqrt(2) if ball else -1)
    got = np.mean(E * chi * np.exp(-1j * om * x)); pred = np.mean(amp * x**e * np.sin(om * x + np.pi / 4) * chi * np.exp(-1j * om * x))
    print(f"{'ball' if ball else 'disk'} K={K}: coefficient {got:.4f}, square orbit prediction {pred:.4f}; "
          f"E/k^{e} on [K,2K]: min {np.min(E / x**e):.3f} max {np.max(E / x**e):.3f}")
