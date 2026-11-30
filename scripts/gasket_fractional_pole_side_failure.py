#!/usr/bin/env python3
"""Theorem FU: monotonicity in n fails for EVERY n, next to the pole -2^(n-1) of G_n (FS's kept limits '(-2^(n-1), -15/2)', 'n >= 7 below -3').

Setting (FL/FS): G_n(alpha) = int_0^oo t^-alpha f_n dt, f_n > 0 from FL's product form (Z_0 = 5^-n t, Z_(k+1) = Z_k (Z_k + 5),
  P = prod_(k<n) (5/3)(Z_k+3)/(Z_k+5), 1/R = 3P + (t/2) 3^-n (1 + (3/5)^n P), f_n = 1/(2 (1/R)(5 + Z_(n-1)))), finite exactly on (-2^(n-1), 1) (FS.2).
  K = 2^(n-1), Delta_n = G_(n+1) - G_n (real-analytic on (-K, 1)).

FU.1 (THEOREM, every n >= 1, hand proof; exact-rational cross-check n = 1..NCHECK).  With s = 5 2^n, T_n = 5^n s = 5^(n+1) 2^n:
  (L) f_n(t) >= lam_n t^-(K+1) for t >= T_n, lam_n = (100/429) 3^n 5^(nK).
      Proof: t >= 5^n s gives Z_0 >= s, Z_k >= s^(2^k); 1/R <= 3 (5/3)^n + t 3^-n <= t 3^-n (1 + 3/s) <= (13/10) t 3^-n;
      5 + Z_(n-1) = Z_0^K Q, Q = prod_(k<=n-2) (1 + 5/Z_k)^(2^(n-2-k)) (1 + 5/Z_(n-1)), log Q <= 1/4 + 1/(4s) + 5/s^2 <= 0.275 (n >= 2), Q <= 3/2 (n = 1),
      so Q <= 33/20 and f_n >= 3^n 5^(nK) / (2 (13/10)(33/20) t^(K+1)).
  (U) f_(n+1)(t) <= (3^(n+1)/t) min(1/5, w^-K, (5/w)^(2K)), w = t/5^n, for all t > 0  (1/R >= 3 + t/(2 3^(n+1)); Z_n >= 5^n Z_0 ... >= (5 Z_0)^K = w^K, Z_n >= Z_0^(2K)),
      hence for 0 <= a <= K:  G_(n+1)(-a) <= int_0^1 f + int_1^oo t^K f <= U_n := 1/30 + 3^(n+1) 5^(nK) (161/50 + 6/(5K))   (ln 25 < 161/50).
  (D) For alpha = -K + eps, 0 < eps <= K:  G_n(alpha) >= lam_n int_(T_n)^oo t^(-1-eps) dt = lam_n T_n^-eps / eps, so
      Delta_n(alpha) <= U_n - lam_n T_n^-eps/eps < 0  whenever  eps <= eps_n := r_n/(1 + r_n L_n),  r_n = lam_n/U_n,  L_n = (n+1) 1.6095 + n 0.6932 >= ln T_n
      (eps T^eps <= eps e^(eps L) < eps/(1 - eps L) <= r_n); in the script 1/r_n is replaced by the
      rational upper bound (429/100)(3(161/50 + 6/(5K)) + 1/(30 3^n)), which decreases in n and is < 57 at n = 1, so eps_n >= 1/(60 + 3n) for every n >= 1.
FU.2 (THEOREM, FU.1 + cited FF/FH (Delta_n > 0 on [-1, 1), n >= 2), FL.2 (n = 4..11) and FK.5(c) (n >= 12) (Delta_n > 0 on [-3, -1])).
      KEPT FAILURE of monotonicity in n for every n: for every n >= 4, Delta_n < 0 on (-K, -K + eps_n] and Delta_n > 0 on [-3, 1), so Delta_n has a sign change
      (a zero of odd order) in (-K + eps_n, -3), and every zero of Delta_n on (-K, 1) lies in (-K + eps_n, -3).  n = 2, 3: same with -1 in place of -3.
FU.3 (THEOREM, arb 256 bit, n in FU_NS, default 4, 5, 6).  Delta_n < 0 on all of [-K + eps_n, -15/2] by cells: MONO cells (for alpha in [x0, x1], a = -alpha:
      G_(n+1) <= int_0^1 t^(-x1) f + int_1^oo t^(-x0) f, G_n >= int_1^(5^60) t^(-x1) f_n; arb blocks [5^m, 5^(m+1)], FS.1 tail for G_(n+1)), and FS's Taylor
      cells (FS.1 tails) where eps = alpha + K >= nK/60 + 1; a cell counts only if the whole enclosure is < 0, exact gap-free rational coverage.  With FU.1 and FQ/FR, Delta_n < 0 on (-K, beta_n):
      beta_n is the ONLY sign change of Delta_n on its whole window (-K, 1).
Functions on a graph, not a flux. Nothing here is thrust. No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations
import os
import sys
import time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_below_minus3_crossing as fo  # noqa: E402
import gasket_fractional_below_minus3_n6 as fs  # noqa: E402
import gasket_fractional_corner_h_alpha_monotone_negative as fl  # noqa: E402

LN5_UP, LN2_UP, LN25_UP = Fr(16095, 10000), Fr(6932, 10000), Fr(161, 50)
NCHECK = int(os.environ.get("FU_NCHECK", "7"))
NPRINT = 40
FU_NS = tuple(int(x) for x in os.environ.get("FU_NS", "4,5,6").split(","))
END = Fr(-15, 2)
M = 60
TOL = 34
MAXD = int(os.environ.get("FU_MAXD", "7"))


def K_(n):
    return 2 ** (n - 1)


def lam(n):
    return Fr(100, 429) * 3 ** n * 5 ** (n * K_(n))


def U(n):
    return Fr(1, 30) + 3 ** (n + 1) * 5 ** (n * K_(n)) * (LN25_UP + Fr(6, 5 * K_(n)))


def T(n):
    return 5 ** (n + 1) * 2 ** n


def L(n):
    return (n + 1) * LN5_UP + n * LN2_UP


def inv_r(n):
    """rational upper bound for 1/r_n = U_n/lam_n = (429/100)(3 (161/50 + 6/(5K)) + 1/(30 3^n 5^(nK))) (5^(nK) >= 1 dropped)."""
    return Fr(429, 100) * (3 * (LN25_UP + Fr(6, 5 * K_(n))) + Fr(1, 30 * 3 ** n))


def eps(n):
    """eps_n = 1/(1/r_n + L_n), with 1/r_n replaced by its upper bound inv_r(n)."""
    return 1 / (inv_r(n) + L(n))


def _tr(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def exact_checks(n):
    """FU.1 (L) for f_n and (U) for f_(n+1), as coefficientwise polynomial inequalities on FL's exact N/D."""
    K = K_(n)
    num, den = (_tr(x) for x in fl.f_rational(n))
    tk = fl._pmul([Fr(0)] * (K + 1) + [Fr(1)], num)
    lo = _tr(fl._pshift(fl._padd(tk, fl._pscale(den, -lam(n))), T(n)))
    m = n + 1
    num, den = (_tr(x) for x in fl.f_rational(m))
    out = {"L": bool(lo) and all(x >= 0 for x in lo)}
    for name, c, e in (("U1", Fr(3 ** m, 5), 1), ("U2", Fr(3 ** m * 5 ** (n * K)), K + 1), ("U3", Fr(3 ** m * 5 ** (2 * m * K)), 2 * K + 1)):
        te = fl._pmul([Fr(0)] * e + [Fr(1)], num)
        p = _tr(fl._padd(fl._pscale(den, c), fl._pscale(te, -1)))
        out[name] = bool(p) and all(x >= 0 for x in p)
    return out


def constant_checks():
    """exact-rational checks of the constants, and of the uniform bound eps_n >= 1/(60 + 3n).
    ln y < x  <=  y < sum_(k<=30) x^k/k!  (all terms positive);  e^x <= sum_(k<=30) x^k/k! + 3 x^31/31!  for 0 < x < 1."""
    import math

    def exp_lo(x, N=30):
        return sum(Fr(x) ** k / math.factorial(k) for k in range(N + 1))
    ok = 5 < exp_lo(LN5_UP) and 2 < exp_lo(LN2_UP) and 25 < exp_lo(LN25_UP)
    x = Fr(275, 1000)
    ok &= exp_lo(x) + 3 * x ** 31 / math.factorial(31) < Fr(33, 20) and Fr(3, 2) <= Fr(33, 20)
    # log Q bound for n >= 2 with s = 5 2^n >= 20: 1/4 + 1/(4s) + 5/s^2 <= 1/4 + 1/80 + 5/400
    ok &= Fr(1, 4) + Fr(1, 80) + Fr(5, 400) <= Fr(275, 1000)
    ok &= Fr(100, 429) == 1 / (2 * Fr(13, 10) * Fr(33, 20)) and 1 + Fr(3, 10) <= Fr(13, 10)
    # U_n/lam_n <= inv_r(n) (exact for small n), inv_r decreasing in n (each term is), inv_r(1) < 57
    ok &= all(U(n) / lam(n) <= inv_r(n) for n in range(1, 7))
    ok &= inv_r(1) < 57 and all(inv_r(n + 1) < inv_r(n) for n in range(1, NPRINT))
    # 1/eps_n = 1/r_n + L_n <= 57 + 1.6095 (n+1) + 0.6932 n <= 60 + 3n for all n >= 1 (linear, checked at n = 1 and slope 2.3027 < 3)
    ok &= 57 + LN5_UP * 2 + LN2_UP <= 63 and LN5_UP + LN2_UP < 3
    ok &= all(eps(n) >= Fr(1, 60 + 3 * n) for n in range(1, NPRINT + 1))
    return ok


# ---------------- FU.3: certified cells on [-K + eps_n, -15/2] ----------------
_C = {}


def _f(n):
    if n not in _C:
        num, den = (_tr(x) for x in fl.f_rational(n))
        N, D = fo._horner(num), fo._horner(den)
        _C[n] = (lambda t: N(t) / D(t))
    return _C[n]


def _blocks(f, A, m0, m1):
    from flint import acb, arb

    def F(z, an):
        return (A * z.log()).exp() * f(z)
    s = arb(0)
    for m in range(m0, m1):
        s += acb.integral(F, arb(5) ** m, arb(5) ** (m + 1), rel_tol=arb(2) ** -TOL, abs_tol=arb(2) ** -(TOL + 30)).real
    return s


def mono(n, x0, x1):
    """certified upper bound for sup of Delta_n over [x0, x1] (x0 < x1 < 1 - ..., x0 > -K): monotone-in-exponent split."""
    from flint import arb, ctx
    ctx.prec = fo.PREC
    amin, amax = fo._q(-x1), fo._q(-x0)
    assert -x1 >= 0 and -x0 < K_(n + 1)
    f1, f2 = _f(n), _f(n + 1)
    eps0 = arb(5) ** fo.EPS_EXP
    up = eps0 / 30 + _blocks(f2, amin, fo.EPS_EXP, 0) + _blocks(f2, amax, 0, M)
    k2 = K_(n + 1) + 1
    Tm = arb(5) ** M
    up += fo._q(fs.C_up(n + 1)) * Tm ** (amax + 1 - k2) / (k2 - 1 - amax)
    lo = _blocks(f1, amin, 0, M)
    return up - lo


def taylor(n, x0, x1):
    """FS's Taylor/Lagrange enclosure of Delta_n on [x0, x1] (needs the FS.1 tail of G_n to be small)."""
    fs.N_STEP = n
    fs._CACHE.clear()
    return fs.enclose(x0, x1, "neg")


def taylor_ok(n, x0):
    """FS.1 tail of G_n at T = 5^60 is <= 3^n 5^(nK - 60 eps)/eps: use Taylor cells only where eps = x0 + K >= nK/60 + 1."""
    return x0 + K_(n) >= Fr(n * K_(n), M) + 1


def cell(n, x0, x1, depth=0):
    assert x0 < x1
    tries = ("taylor", "mono") if taylor_ok(n, x0) else ("mono",)
    for how in tries:
        d = taylor(n, x0, x1) if how == "taylor" else mono(n, x0, x1)
        if bool(d.upper() < 0):
            return [(x0, x1, float(d.upper()), depth, how)]
    if depth >= MAXD:
        raise RuntimeError(f"n={n}: not certified on [{x0},{x1}]: {d.str(6, radius=True)}")
    m = (x0 + x1) / 2
    return cell(n, x0, m, depth + 1) + cell(n, m, x1, depth + 1)


def partition(n):
    K = K_(n)
    lo = -K + eps(n)
    pts = [lo]
    d = eps(n)
    while -K + 2 * d < -K + Fr(1, 2):
        d *= 2
        pts.append(-K + d)
    x = -K + Fr(1, 2)
    while x < END - Fr(1, 2):
        pts.append(x)
        x += Fr(1, 4)
    pts.append(END)
    return [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]


def job(args):
    n, x0, x1 = args
    try:
        return n, cell(n, x0, x1)
    except RuntimeError as e:
        return n, str(e)


def covered(cells, lo, hi):
    cells = sorted((a, b) for a, b, *_ in cells)
    if not cells or cells[0][0] != lo or cells[-1][1] != hi:
        return False
    return all(cells[i][1] == cells[i + 1][0] for i in range(len(cells) - 1))


def main():
    from multiprocessing import Pool
    t0 = time.time()
    ok = True
    for n in range(1, NCHECK + 1):
        r = exact_checks(n)
        good = all(r.values())
        ok &= good
        print(f"FU.1 n={n}: (L) f_n >= lam_n t^-(K+1) on t >= T_n {r['L']}; (U) f_(n+1) <= 3^(n+1)/(5t) {r['U1']}, <= 3^(n+1) 5^(nK) t^-(K+1) {r['U2']}, "
              f"<= 3^(n+1) 5^(2(n+1)K) t^-(2K+1) {r['U3']}  [{'OK' if good else 'FAIL'}]", flush=True)
    # negative control: doubling lam_4 beyond the true asymptote (3^n 5^(nK)/2) must fail the (L) coefficient test
    num, den = (_tr(x) for x in fl.f_rational(4))
    tk = fl._pmul([Fr(0)] * 9 + [Fr(1)], num)
    bad = _tr(fl._pshift(fl._padd(tk, fl._pscale(den, -Fr(3 ** 4 * 5 ** 32))), T(4)))
    ctrl = not all(x >= 0 for x in bad)
    print("control: lam_4 = 3^4 5^32 (> true limit 3^4 5^32/2) rejected:", ctrl)
    ok &= ctrl
    cc = constant_checks()
    ok &= cc
    print("FU.1 constants (ln 5, ln 2, ln 25 rational upper bounds; Q <= 33/20; 1/r_n decreasing, 1/r_1 < 57; eps_n >= 1/(60+3n) n <= 40):", cc)
    for n in list(range(1, 11)) + [20, 40]:
        e = eps(n)
        print(f"  n={n:2d}: K={K_(n)}, 1/r_n <= {float(inv_r(n)):.4f}, ln T_n <= {float(L(n)):.4f}, eps_n = {float(e):.6g} (>= 1/(60+3n) = {1 / (60 + 3 * n):.6g}), "
              f"Delta_n < 0 on (-{K_(n)}, {float(-K_(n) + e):.8g}]")
    print(f"exact checks {time.time() - t0:.1f} s", flush=True)
    J = [(n, a, b) for n in FU_NS for a, b in partition(n)]
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    with Pool(workers) as pool:
        res = pool.map(job, J, chunksize=1)
    cells = {n: [] for n in FU_NS}
    for n, r in res:
        if isinstance(r, str):
            ok = False
            print("FAIL", r, flush=True)
            continue
        cells[n] += r
    for n in FU_NS:
        cs = sorted(cells[n])
        for a, b, u, dep, how in cs:
            print(f"FU.3 n={n} {how:6s} [{float(a):.8f},{float(b):.8f}] Delta_{n} <= {u:.4g} (depth {dep})")
        cov = covered(cs, -K_(n) + eps(n), END)
        ok &= cov
        print(f"FU.3 n={n}: [-{K_(n)}+eps_{n}, -15/2] cells {len(cs)} (mono {sum(c[4] == 'mono' for c in cs)}, taylor {sum(c[4] == 'taylor' for c in cs)}), "
              f"covered {cov}, max upper bound {max(c[2] for c in cs) if cs else None}", flush=True)
    print(f"runtime {time.time() - t0:.1f} s")
    print("FU certified" if ok else "FU FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
