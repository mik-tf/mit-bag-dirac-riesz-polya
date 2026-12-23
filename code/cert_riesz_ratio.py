"""Interval certificate (mpmath.iv, 40 digits): Riesz means of order g < 1 that exceed the Weyl term.
Floats only locate candidate roots; each root used is then proved by an interval sign change.
A missed root would only lower the certified value, so completeness is not needed here."""
from mpmath import iv, mp
from scipy.special import jv
from scipy.optimize import brentq
iv.dps = 40; mp.dps = 40
d = mp.mpf(2)**-36

def A(nu, x):               # sum_j (-x^2/4)^j / (j! (nu+1)_j) with a geometric tail bound
    X = x*x/4; t = iv.mpf(1); s = t; j = 0
    while j < 90:
        j += 1; t = -t*X/(j*(nu+j)); s += t
    q = (X/((j+1)*(nu+j+1))).b; assert q < 0.5
    T = 2*abs(t).b
    return s + iv.mpf([-T, T])

def F(kap, x):              # sign of J_{kap-1/2}^2 - J_{kap+1/2}^2
    nu = iv.mpf(kap) - 0.5
    return A(nu, x)**2 - (x/(2*(nu+1)))**2*A(nu+1, x)**2

def roots(ball, K):
    out = []; kap = 1.0 if ball else 0.5
    while kap < K:
        f = lambda x: jv(kap-.5, x)**2 - jv(kap+.5, x)**2
        x = kap; want = 1
        while x < K:
            y = min(x+.1, K)
            if f(x)*f(y) < 0:
                r = brentq(f, x, y, xtol=1e-13); lo, hi = mp.mpf(r)-d, mp.mpf(r)+d
                a, b = F(kap, iv.mpf(lo)), F(kap, iv.mpf(hi))
                assert (a.a > 0 and b.b < 0) if want == 1 else (a.b < 0 and b.a > 0)
                want = -want; out.append((iv.mpf([lo, hi]), int(2*kap) if ball else 1))
            x = y
        kap += 1
    return out

for ball, gs, ks in ((0, "0.5", "1.794"), (0, "0.65", "5.163"), (0, "0.653", "5.1666"), (1, "0.5", "24.66")):
    dm = 3 if ball else 2; C = 4/(9*iv.pi) if ball else iv.mpf(1)/4
    g, k = iv.mpf(gs), iv.mpf(ks); s = iv.mpf(0); n = 0
    for I, w in roots(ball, float(k.b)):
        if I.b < k.a: s += w*iv.exp(g*iv.log(k-I)); n += w
    den = iv.mpf(1); fac = 1
    for i in range(1, dm+1): den *= g+i; fac *= i
    q = s*den/(C*fac*iv.exp((dm+g)*iv.log(k)))
    assert q.a > 1
    print("ball" if ball else "disk", "order", gs, "k", ks, "proved roots below k (counted)", n, "R/Weyl >=", mp.nstr(mp.mpf(q.a), 10), "PASS")
