#!/usr/bin/env python3
"""Theorem FO: monotonicity in n FAILS below -3 at n = 4 (FN's open item 'monotonicity below -3'); KEPT FAILURE with explicit witnesses.

Setting: G_n(alpha) = int_0^oo t^-alpha f_n dt, f_n = N_n/D_n exact rational (FL), finite exactly on (-2^(n-1), 1) for n <= 6 (FN.3).
  FO.1 (THEOREM, arb 256 bit + FN.2 tails).  Delta_4(alpha) := G_5(alpha) - G_4(alpha) is a certified enclosure at each rational alpha below, via
        int_0^eps (ball bound of f_n on [0,eps]), Arb integration on log blocks [5^m, 5^(m+1)], m = -30..M-1, and the tail t >= 5^M bounded by
        |f_n| <= C_n t^-k_n (FN.2, 5^M >= T_n): int_(5^M)^oo t^-alpha |f_n| <= C_n 5^(M(1-alpha-k_n))/(alpha+k_n-1).
  FO.2 (KEPT FAILURE, certified).  G_5 < G_4 at the witnesses alpha in WIT_NEG (enclosures printed, upper endpoint < 0), G_5 > G_4 at alpha in WIT_POS.
        By continuity of G_4, G_5 on (-8, 1) (FN.3) there is a zero beta_4 of Delta_4 in (-8, -3) (IVT); the witnesses bracket it: G_5 < G_4 at -7/2 and G_5 > G_4 at -13/4, so beta_4 in (-7/2, -13/4).
        Uniqueness of beta_4 is NOT proved (OPEN).  So G_n is NOT increasing in n for all of n >= 4 near -8: the start index k(alpha) of FL.5 exceeds 4 for alpha < beta_4.
Functions on a graph, not a flux.  Nothing here is thrust.  No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations
import sys
import time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_corner_h_alpha_monotone_negative as fl  # noqa: E402
import gasket_fractional_finiteness_window as fn  # noqa: E402

PREC = 256
EPS_EXP = -30
WIT_NEG = [Fr(-15, 2), Fr(-7), Fr(-4), Fr(-7, 2)]
WIT_POS = [Fr(-13, 4), Fr(-3)]


def _q(x):
    from flint import arb
    x = Fr(x)
    return arb(x.numerator) / x.denominator


def _horner(c):
    from flint import acb
    cc = [_q(x) for x in c]

    def ev(t):
        r = acb(0)
        for a in reversed(cc):
            r = r * t + a
        return r
    return ev


def make(n):
    num, den = (fn._trim(x) for x in fl.f_rational(n))
    N, D = _horner(num), _horner(den)
    return (lambda t: N(t) / D(t)), len(den) - len(num), fn.certify(n)


def Gdiff(a, n=4, M=None, tol=40):
    """certified enclosure of G_(n+1)(a) - G_n(a) (a rational in (-2^(n-1), 1))."""
    from flint import acb, arb, ctx
    ctx.prec = PREC
    A = _q(a)
    f1, k1, c1 = make(n)
    f2, k2, c2 = make(n + 1)
    if M is None:
        M = 40
        while True:   # tail bound < 1e-6 and 5^M >= T
            T = arb(5) ** M
            tail = _tail(a, c1, c2, M)
            if tail < 1e-6 and 5 ** M >= max(c1["T"], c2["T"]):
                break
            M += 20
    eps = arb(5) ** EPS_EXP
    ball = acb(arb(eps / 2, eps / 2))
    fb = (f2(ball) - f1(ball)).real
    head = abs(fb) * eps ** (1 - A) / (1 - A)   # |int_0^eps| <= head
    def F(z, an):
        return (f2(z) - f1(z)) * (-A * z.log()).exp()
    tot = arb(0)
    for m in range(EPS_EXP, M):
        tot += acb.integral(F, arb(5) ** m, arb(5) ** (m + 1), rel_tol=arb(2) ** -tol, abs_tol=arb(2) ** -(tol + 30)).real
    err = head.upper() + _tail_arb(a, c1, c2, M).upper()
    return tot + arb(0, err), M


def _tail_arb(a, c1, c2, M):
    from flint import arb
    A = _q(a)
    s = arb(0)
    for c in (c1, c2):
        C = arb(c["C"].numerator) / c["C"].denominator
        k = c["k"]
        s += C * arb(5) ** (M * (1 - A - k)) / (A + k - 1)
    return s


def _tail(a, c1, c2, M):
    return float(_tail_arb(a, c1, c2, M).upper())


def float_sign(a, n=4, lo=1e-12, hi=1e9, N=6000):
    """CI sanity (non-rigorous): Simpson in log t of int t^-a (f_(n+1) - f_n), float Horner."""
    import math
    P = [[float(x) for x in fn._trim(p)] for p in fl.f_rational(n)] + [[float(x) for x in fn._trim(p)] for p in fl.f_rational(n + 1)]
    def ev(c, t):
        r = 0.0
        for x in reversed(c):
            r = r * t + x
        return r
    x0, x1 = math.log(lo), math.log(hi)
    h = (x1 - x0) / N
    s = 0.0
    for i in range(N + 1):
        t = math.exp(x0 + i * h)
        d = ev(P[2], t) / ev(P[3], t) - ev(P[0], t) / ev(P[1], t)
        s += (1 if i in (0, N) else (4 if i % 2 else 2)) * t ** (1 - a) * d
    return s * h / 3


def main():
    t0 = time.time()
    ok = True
    for a in WIT_NEG + WIT_POS:
        d, M = Gdiff(a)
        good = bool(d.upper() < 0) if a in WIT_NEG else bool(d.lower() > 0)
        ok &= good
        print(f"alpha={a}: G_5-G_4 in {d} (M={M}) {'NEG' if a in WIT_NEG else 'POS'} [{'OK' if good else 'FAIL'}]", flush=True)
    lo, hi = Fr(-7, 2), Fr(-13, 4)   # sign - at lo, + at hi (witnesses above)
    print(f"beta_4 in ({lo}, {hi}) = ({float(lo):.4f}, {float(hi):.4f}) (IVT; uniqueness OPEN)")
    print(f"runtime {time.time() - t0:.1f} s")
    print("FO certified" if ok else "FO FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
