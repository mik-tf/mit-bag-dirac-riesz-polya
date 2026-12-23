/* cert_mitbag.c
 *
 * Interval certificate for the MIT bag (infinite mass, massless) Dirac
 * operator on the unit disk and on the unit ball:
 *
 *     R_1(k) = sum mult * (k - r)_+  <  W_1(k)      for 0 < k <= K0,
 *
 * with W_1 = k^3/12 (disk, K0 = 1620) and W_1 = k^4/(9 pi) (ball, K0 = 3850).
 * The range k >= K0 is covered by the paper proof plus cert_tail.py.
 *
 * Arithmetic: IEEE binary64, round to nearest, no change of rounding mode.
 * Every elementary operation is followed by an outward step of at least one
 * unit in the last place.  No libm call, no square root instruction, no fused
 * multiply-add.  Only + - * / and comparisons are used; square roots and
 * arctangents are enclosed by hand (functions iv_sqrt and iv_atan).
 *
 * Part 1 (root table): each positive root is replaced by a certified lower
 *   bound r^- on a dyadic grid.  The certificate is an exact count of the
 *   roots of one mode below r^-, read off from the signs of an interval
 *   recurrence for Bessel quotients.  Sums are exact 64 bit integers.
 * Part 2 (grid): the one-mode estimate (Lemmas B, C, D of the paper) is
 *   summed at grid points, and convexity of R_1 covers the gaps.
 * Part 3 (witnesses): exact counts at four points where N - W_0 changes sign.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

#define EPS 2.220446049250313080847e-16 /* 2^-52 */
#define TINY 1e-300
#define AI static inline __attribute__((always_inline))
typedef struct { double lo, hi; } iv;

AI double ab(double x) { return x < 0 ? -x : x; }
AI double dn(double x) { return x - (ab(x) * EPS + TINY); }
AI double up(double x) { return x + (ab(x) * EPS + TINY); }
AI iv I(double x) { iv r = { x, x }; return r; }
AI iv add(iv a, iv b) { iv r = { dn(a.lo + b.lo), up(a.hi + b.hi) }; return r; }
AI iv sub(iv a, iv b) { iv r = { dn(a.lo - b.hi), up(a.hi - b.lo) }; return r; }
/* product of two nonnegative intervals */
AI iv mulp(iv a, iv b) { iv r = { dn(a.lo * b.lo), up(a.hi * b.hi) }; return r; }
/* quotient, nonnegative numerator, positive denominator */
AI iv divp(iv a, iv b) { iv r = { dn(a.lo / b.hi), up(a.hi / b.lo) }; return r; }

static void die(const char *m) { printf("FAIL: %s\n", m); exit(1); }

/* sqrt(a) for an exactly representable a > 0; g is any positive guess.
 * For every r > 0 the number sqrt(a) lies between r and a/r. */
AI iv iv_sqrt(double a, double g) {
    int i;
    double q, o;
    for (i = 0; i < 200; i++) {
        o = g;
        g = 0.5 * (g + a / g);
        if (ab(g - o) <= 1e-9 * g) break;
    }
    q = a / g;
    iv r;
    r.lo = q < g ? dn(q) : g;
    r.hi = q < g ? g : up(q);
    return r;
}

/* arctan t for 0 <= t <= 1/60: alternating series, first omitted t^9/9 */
AI iv atan_small(iv t) {
    static const double d3 = 3, d5 = 5, d7 = 7, d9 = 9;
    iv t2 = mulp(t, t), s, u, v;
    /* t (1 - t2/3 + t2^2/5 - t2^3/7 + [0, t2^4/9]) */
    v = divp(mulp(t2, t2), I(d9)); v.lo = 0;
    u = add(sub(divp(I(1), I(d5)), divp(t2, I(d7))), v);
    s = add(sub(I(1), divp(t2, I(d3))), mulp(mulp(t2, t2), u));
    return mulp(t, s);
}

#define NT 64
static iv TAB[NT + 1], PI, HPI, TWOPI_INV; /* TWOPI_INV encloses 2/pi */

static void init_tab(void) {
    int i;
    TAB[0] = I(0);
    for (i = 1; i <= NT; i++) { /* atan a - atan b = atan((a-b)/(1+ab)) */
        double p = 1.0 + (double)i * (i - 1) / (NT * NT); /* exact */
        TAB[i] = add(TAB[i - 1], atan_small(divp(I(1.0 / NT), I(p))));
    }
    PI = mulp(I(4), TAB[NT]);
    HPI = mulp(I(2), TAB[NT]);
    TWOPI_INV = divp(I(2), PI);
}

/* arctan(y), 0 <= y <= 1 */
AI iv iv_atan(iv y) {
    int i = (int)(y.lo * NT);
    double c;
    iv num, den;
    if (i > NT) i = NT;
    if (i < 0) i = 0;
    c = (double)i / NT;
    num.lo = dn(y.lo - c); if (num.lo < 0) num.lo = 0;
    num.hi = up(y.hi - c);
    if (!(num.hi <= 1.0 / 62)) die("atan range");
    den = add(I(1), mulp(y, I(c)));
    return add(TAB[i], atan_small(divp(num, den)));
}

/* ------------------------------------------------------------------ */
/* Part 1: root table                                                  */
/* ------------------------------------------------------------------ */
/* twok = 2 kappa.  rho_kappa = J_{kappa+1/2}(x)/J_{kappa-1/2}(x)
 *   rho_kappa = 1/((2 kappa+1)/x - rho_{kappa+1}),  0<rho<1 if kappa>=x */
static int top2(double x, int twok) {
    int a = twok, m;
    double c = 1;
    while (c * c * c < x) c += 1;
    m = (int)(2 * (x + 12 * c + 20));
    while (a < m) a += 2;
    return a;
}

static double rho_d(double x, int twok) {
    int a = top2(x, twok);
    double r = 0.5;
    for (a -= 2; a >= twok; a -= 2) r = 1.0 / ((a + 1) / x - r);
    return r;
}

static double maxwid;
/* exact number of roots of mode kappa in (0,x); -1 if undecided.
 * If cnt != NULL, returns counts for every kappa >= the given one. */
static long count_iv(double x, int twok, long *cnt) {
    int a = top2(x, twok);
    iv r = { 0, 1 };
    long nz = 0, n = -1;
    if (!((double)a >= 2 * x)) die("top");
    if (cnt) cnt[a / 2] = 0;
    for (a -= 2; a >= twok; a -= 2) {
        double plo = dn((double)(a + 1) / x), phi = up((double)(a + 1) / x);
        double dlo = dn(plo - r.hi), dhi = up(phi - r.lo);
        if (dlo <= 0 && dhi >= 0) return -1;
        r.lo = dn(1.0 / dhi);
        r.hi = up(1.0 / dlo);
        if (r.hi < 0) nz++;
        if (cnt || a == twok) {
            if (r.hi < -1) n = 2 * nz - 1;
            else if (r.lo > -1 && r.hi < 1) n = 2 * nz;
            else if (r.lo > 1) n = 2 * nz + 1;
            else return -1;
            if (cnt) cnt[a / 2] = n;
        }
    }
    if (r.hi - r.lo > maxwid && r.hi < 2 && r.lo > -2) maxwid = r.hi - r.lo;
    return n;
}

#define SC 268435456.0 /* 2^28 */
typedef struct { int64_t r; int32_t m; int32_t twok; } ev;
static ev *E;
static long NE;
static int cmp(const void *a, const void *b) {
    const ev *p = a, *q = b;
    if (p->r != q->r) return p->r < q->r ? -1 : 1;
    return (p->twok > q->twok) - (p->twok < q->twok);
}

static double sq_d(double a) { iv r = iv_sqrt(a, a > 1 ? a : 1); return r.lo; }

static iv W1(int ball, double c) {
    iv C = I(c), c2 = mulp(C, C);
    if (!ball) return divp(mulp(c2, C), I(12));
    return divp(mulp(c2, c2), mulp(I(9), PI));
}
static iv W0(int ball, double c) {
    iv C = I(c), c2 = mulp(C, C);
    if (!ball) return divp(c2, I(4));
    return divp(mulp(I(4), mulp(c2, C)), mulp(I(9), PI));
}

static void table(int ball, double K) {
    int twok;
    long i, n, N = 0, distinct = 0;
    __int128 A = 0; /* sum mult * r^-, in units 2^-28 */
    int64_t Kf = (int64_t)(K * SC);
    double worst = 1e300, wat = 0, w2 = 1e300, w2at = 0;
    E = malloc(sizeof(ev) * 400000);
    if (!E) die("mem");
    NE = 0; maxwid = 0;
    for (twok = ball ? 2 : 1; twok < 2 * K; twok += 2) {
        double ka = 0.5 * twok, x, cr = 1, s, dx;
        for (i = 0; i < 40; i++) cr = (2 * cr + ka / (cr * cr)) / 3;
        x = ka + 0.885 * cr;
        for (n = 0;; n++) {
            double sg = (n & 1) ? -1 : 1, rm;
            int64_t f;
            int t;
            long c;
            for (i = 0; i < 60; i++) {
                double r = rho_d(x, twok), tt, th;
                tt = (r - sg) / (r * sg + 1) ;          /* tan(theta-target) */
                th = 1 - (ka / x) * 2 * r / (1 + r * r); /* theta' */
                dx = -tt / (1 + 0.4 * tt * tt) / th;
                if (dx > 0.3 * cr) dx = 0.3 * cr;
                if (dx < -0.3 * cr) dx = -0.3 * cr;
                if (x + dx <= ka) dx = 0.5 * (ka - x);
                x += dx;
                if (ab(dx) < 1e-11 * x) break;
            }
            f = (int64_t)((x - 1e-9) * SC);
            for (t = 0; t < 8; t++) { /* move down if undecided */
                rm = (double)f / SC;
                c = count_iv(rm, twok, NULL);
                if (c >= 0) break;
                f -= 64;
            }
            if (c < 0 || c > n) {
                printf("twok=%d n=%ld x=%.9f c=%ld\n", twok, n, x, c);
                die("root count");
            }
            if (f >= Kf) break; /* roots n, n+1, ... are all > K */
            if (NE >= 400000) die("size");
            E[NE].r = f; E[NE].m = ball ? twok : 1; E[NE].twok = twok; NE++;
            s = 1.5708 * x / sq_d(x * x - ka * ka);
            { double y = x + 0.5 * s; s = 1.5708 * y / sq_d(y * y - ka * ka); }
            x += s;
        }
        distinct += n;
    }
    qsort(E, NE, sizeof(ev), cmp);
    for (i = 0; i < NE; i++) {
        double a = (double)E[i].r / SC, b, c, num, e1, e2, lo;
        int64_t cf;
        int j;
        iv g, w;
        N += E[i].m; A += (__int128)E[i].m * E[i].r;
        b = i + 1 < NE ? (double)E[i + 1].r / SC : K;
        /* R(k) <= N k - A on [a,b].  Tangent of the convex W1 at c. */
        c = a;
        for (j = 0; j < 60; j++) { /* approximate solution of W0(c) = N */
            iv w0 = W0(ball, c);
            c -= (w0.lo - (double)N) / ((ball ? 3 : 2) * w0.lo / c);
        }
        if (c < a) c = a;
        if (c > b) c = b;
        cf = (int64_t)(c * SC);
        c = (double)cf / SC; /* may sit one unit below a, harmless */
        num = (double)((__int128)N * cf - A); /* rounded once */
        num = up(num) / SC;
        w = W1(ball, c);
        lo = dn(w.lo - num);
        g = sub(W0(ball, c), I((double)N));
        e1 = g.lo < 0 && b > c ? dn(g.lo * up(b - c)) : 0;
        e2 = g.hi > 0 && a < c ? dn(-g.hi * up(c - a)) : 0;
        lo = dn(lo + (e1 < e2 ? e1 : e2));
        if (!(lo > 0)) die("R1 < W1 in table");
        { double z = dn(lo / up(ball ? up(b * b) : b));
          if (z < worst) { worst = z; wat = c; }
          if (c >= 100 && z < w2) { w2 = z; w2at = c; } }
    }
    printf("%s table: K=%.2f distinct roots=%ld counted roots=%ld first=%.8f\n",
           ball ? "ball" : "disk", K, distinct, N, (double)E[0].r / SC);
    printf("%s table: R1<W1 on (0,K]; min (W1-R1)/k^%d >= %.6f near k=%.4f; "
           "for k>=100: >= %.6f near k=%.4f; max quotient width %.1e\n",
           ball ? "ball" : "disk", ball ? 2 : 1, worst, wat, w2, w2at, maxwid);
    free(E);
}

/* ------------------------------------------------------------------ */
/* Part 2: grid                                                        */
/* ------------------------------------------------------------------ */
/* upper bound for R_1(k) - W_1(k) */
static double grid_point(int ball, double k, long *modes) {
    double kap, g = k, sum = 0, inv12pi = dn(1.0 / up(12 * PI.hi));
    for (kap = ball ? 1.0 : 0.5; kap < k; kap += 1.0) {
        double t = k - kap, D2 = t * (k + kap), J, o1, o2, m, S, rad; /* exact */
        iv D = iv_sqrt(D2, g), th, G, v, w, s, q, pw;
        double qh, P1, P2, sh, ws;
        g = D.lo;
        if (D2 <= kap * kap) th = iv_atan(divp(D, I(kap)));
        else th = sub(HPI, iv_atan(divp(I(kap), D)));
        G = sub(D, mulp(I(kap), th));
        if (G.lo < 0) G.lo = 0;
        v = add(mulp(G, TWOPI_INV), I(0.5));
        /* S(y) = ({y}-{y}^2)/2 - 1/12 is 1/2-Lipschitz */
        m = 0.5 * (v.lo + v.hi);
        rad = up(up(v.hi - m) > up(m - v.lo) ? up(v.hi - m) : up(m - v.lo));
        m = m - (double)(long)m; /* exact */
        S = up(up(0.5 * up(m * up(1 - m)) - dn(1.0 / 12)) + 0.5 * rad);
        w = divp(I(k), D);
        s = divp(I(kap), I(k));
        sh = s.hi;
        q = divp(divp(divp(mulp(I(kap), mulp(I(k), I(k))), I(D2)), I(D2)), I(1));
        qh = q.hi;
        pw = mulp(HPI, w);
        P1 = up(0.5290 + up(sh * up(0.1219 + up(0.0115 * sh))));
        P2 = up(0.2790 + up(sh * up(0.0802 + up(0.0115 * sh))));
        P1 = up(P1); P2 = up(P2); /* decimal constants */
        ws = S > 0 ? up(pw.hi * S) : up(pw.lo * S);
        o1 = up(ws + up(qh * P1));
        o2 = up(up(pw.hi * up(1.0 / 24)) + up(qh * P2));
        J = up(o1 < o2 ? o1 : o2);
        J = up(J + up(up(0.0158) / kap));
        J = up(J - dn(w.lo * inv12pi));
        /* Lemma B: at most one root when (k-kappa)^3 <= 3.914 kappa */
        if (up(up(t * t) * t) <= dn(3.913 * kap)) {
            /* f_k(kappa) >= (8/(15 pi)) t^2 D (2 kappa/(k+kappa))/k */
            double f = dn(8.0 / up(15 * PI.hi));
            f = dn(f * dn(t * t)); f = dn(f * D.lo);
            f = dn(f * dn(2 * kap / (k + kap))); f = dn(f / k);
            f = up(t - f);
            if (f < J) J = f;
        }
        sum = up(sum + (ball ? up(2 * kap * J) : J));
        ++*modes;
    }
    if (ball) /* smooth part: -k^2/(6 pi) + 0.0400 k */
        sum = up(sum + up(up(0.0400001 * k) - dn(dn(k * k) / up(6 * PI.hi))));
    else      /* -k/24 + 0.0052 (1 + log(2k/0.1925)) , k <= 1620 */
        sum = up(sum + up(0.0561 - dn(k / 24)));
    return sum;
}

static void grid(int ball, double a, double b, double h, long *modes) {
    double k, worst = -1e300, at = 0;
    long np = 0;
    for (k = a;; k += h) {
        double u = grid_point(ball, k, modes), kk = k + h, loss, z;
        /* chord loss h^2/8 max W1'' on [k,k+h]: W1''=k/2, 4k^2/(3 pi) */
        loss = ball ? up(up(4 * up(kk * kk)) / dn(3 * PI.lo)) : up(kk / 2);
        loss = up(up(loss * (h * h)) / 8);
        u = up(u + loss);
        z = up(u / dn(ball ? k * k : k));
        if (!(u < 0)) { printf("k=%.4f z=%.6f\n", k, z); die("grid"); }
        if (z > worst) { worst = z; at = k; }
        np++;
        if (k >= b) break;
    }
    printf("%s grid [%.2f,%.2f] step %.2f: %ld points, R1<W1; "
           "min (W1-R1)/k^%d >= %.6f at k=%.2f\n", ball ? "ball" : "disk",
           a, k, h, np, ball ? 2 : 1, -worst, at);
}

/* ------------------------------------------------------------------ */
/* Part 3: count witnesses                                             */
/* ------------------------------------------------------------------ */
static void witness(int ball, double k) {
    static long c[4096];
    long N = 0, i, m = 0;
    iv w = W0(ball, k);
    for (i = 0; i < 4096; i++) c[i] = 0;
    if (count_iv(k, ball ? 2 : 1, c) < 0) die("witness");
    for (i = 0; 2 * i + (ball ? 0 : 1) < 2 * k; i++) {
        N += ball ? 2 * i * c[i] : c[i];
        m += c[i] > 0;
    }
    printf("%s witness k=%.5f: N=%ld (%ld modes), N-W0 in [%.6f, %.6f]\n",
           ball ? "ball" : "disk", k, N, m, dn(N - w.hi), up(N - w.lo));
}

int main(void) {
    long md = 0, mb = 0;
    init_tab();
    printf("pi in [%.15f, %.15f]\n", PI.lo, PI.hi);
    if (!(PI.lo < 3.141592653589794 && PI.hi > 3.141592653589793 &&
          PI.hi - PI.lo < 1e-12)) die("pi");
    witness(0, 9.41288); witness(0, 12.31594);
    witness(1, 11.84879); witness(1, 12.9016);
    table(0, 260);
    grid(0, 250, 400, 0.25, &md);
    grid(0, 400, 1620, 0.5, &md);
    table(1, 600);
    grid(1, 590, 900, 0.25, &mb);
    grid(1, 900, 2000, 0.5, &mb);
    grid(1, 2000, 3850, 0.75, &mb);
    printf("modes evaluated: disk %ld, ball %ld\n", md, mb);
    printf("CERTIFIED: R1<W1 for 0<k<=1620 (disk) and 0<k<=3850 (ball)\n");
    return 0;
}
