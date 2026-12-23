"""Interval certificate for the tail k >= K0 (mpmath.iv, 40 digits).

Evaluates the upper bound of the paper (section "All large k") for
(R_1(k) - W_1(k)) / k^d at k = K0 only.  Every summand divided by k^d is
nonincreasing in k (proved in the paper), so a negative value at K0 settles
all k >= K0.  d = 1, K0 = 1620 on the disk; d = 2, K0 = 3850 on the ball.
"""
from mpmath import iv, mpf
iv.dps = 40
Q = lambda p, q=1: iv.mpf(p) / q
PI = iv.pi


def least(x, y):            # enclosure of min(x, y)
    return iv.mpf([min(x.a, y.a), min(x.b, y.b)])


def tail(k0, ball, a, lam, H):
    k = iv.mpf(k0)
    rk = iv.sqrt(k)
    d = a * iv.exp(iv.log(k) / 3)
    W = 1 / iv.sqrt((d / k) * (2 - d / k))          # w at kappa = k - d
    mu = 2 * k if ball else iv.mpf(1)
    assert (a**3 * k).b <= (Q(3914, 1000) * (k - d)).a    # Lemma B applies
    e = (d + 1) / k
    if ball:
        smooth = -k * k / (6 * PI) + Q(4, 100) * k
        wterm = -(2 * k * k - 2 * k * k * iv.sqrt(e * (2 - e))) / (12 * PI)
        logt = Q(316, 10000) * k
    else:
        smooth = -k / 24 + Q(52, 10000) * (1 + iv.log(2 * k / Q(1925, 10000)))
        z = iv.sqrt(e / 2)                          # arccos(1-e) = 2 arcsin z
        wterm = -(PI * k / 2 - k * 2 * z / iv.sqrt(1 - z * z)) / (12 * PI)
        logt = Q(158, 10000) * (2 + iv.log(2 * k))
    turn = mu * (d + Q(1, 2))**2 / 2
    D2 = d * (2 * k - d)
    err = Q(6625, 10000) * mu * (k * k / (2 * D2) + k**3 / D2**2)
    osc = iv.mpf(0)
    left = PI**2 / 6
    for h in range(1, H + 1):
        s = [iv.sin(PI * p / (2 * h)) for p in range(h + 1)]
        co = [iv.cos(PI * p / (2 * h)) for p in range(h)] + [iv.mpf(0)]
        c = [lam * iv.sqrt(x / h) if i else iv.mpf(0) for i, x in enumerate(s)]

        def weight(p):      # largest weight on the window around kappa_p
            y = least(co[p] + c[p] / rk, 1 - d / k)
            w = 1 / iv.sqrt(1 - y * y)
            return w * 2 * k * y if ball else w
        A = (c[h] * rk + (0 if ball else 1)) * weight(h)
        for p in range(1, h):
            A += (2 * c[p] * rk + 1) * weight(p)
            m = least(c[p], c[p + 1])
            Delta = (Q(2 * h) / PI) * m / (rk * s[p + 1])
            A += 2 / (PI * Delta) / s[p] * (2 * k * co[p] if ball else 1)
        A += mu * W * (1 + W / (2 * h))
        A += mu / iv.sin(PI / (4 * h)) * rk * s[1] / (2 * h * c[1])
        osc += A / h**2
        left -= Q(1, h * h)
    osc = (osc + left * (2 * k * k if ball else PI * k / 2)) / (4 * PI)
    n = k * k if ball else k
    parts = [x / n for x in (smooth, wterm, logt, turn, err, osc)]
    return sum(parts), parts


for name, k0, ball in (("disk", 1620, False), ("ball", 3850, True)):
    best = None
    for a in (5, 6, 7):
        for lam in (5, 6, 7, 8, 9):
            for H in (20, 28, 38):
                t, parts = tail(k0, ball, Q(a, 10), Q(lam, 10), H)
                if best is None or t.b < best[0].b:
                    best = (t, a, lam, H, parts)
    t, a, lam, H, parts = best
    assert t.b < 0
    names = "smooth w log turning error osc".split()
    print(f"{name} K0={k0}: (R1-W1)/k^{2 if ball else 1} <= {float(t.b):.6f} "
          f"for all k >= K0 (a=0.{a}, lambda=0.{lam}, H={H})")
    print("   ", " ".join(f"{n}={float(mpf(p.b)):.5f}" for n, p in zip(names, parts)))
print("CERTIFIED")
