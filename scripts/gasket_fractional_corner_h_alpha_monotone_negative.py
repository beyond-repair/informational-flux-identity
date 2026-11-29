#!/usr/bin/env python3
"""Theorem FL: the small-n steps of monotonicity in n on real alpha in [-3, -1] (FK's kept limit "n <= 11 is not covered for alpha < -1").

Setting (EX/FC/FF): G_n(alpha) = rho^-n H_n(alpha) = int_0^oo t^-alpha f_n dt, convergent exactly for -2^(n-1) < alpha < 1 (EX.1; f_n > 0),
  and G_(n+1) - G_n = int_0^oo t^-alpha (f_(n+1) - f_n) dt = int t^-alpha (h_n - h_(n+1)) dt whenever both are finite.
  Derivatives under the integral: FE.3 (D_n holomorphic on -2^(n-1) < Re alpha < 1), so d/dalpha (G_(n+1) - G_n) = int (-ln t) t^-alpha (h_n - h_(n+1)).

  FL.1 (THEOREM, exact rationals).  f_1 = 15/(2(t^2 + 35 t + 225)) and t^2 f_1 >= 3 for t >= 29, so H_1(alpha) = +oo for every alpha <= -1;
        t^3 f_2 >= 1000 for t >= 150 (polynomial with all coefficients positive after t = 150 + u), so H_2(alpha) = +oo for every alpha <= -2.
        Hence on [-3, -1] the n = 1 step is degenerate: G_1 = +oo while G_2 is finite on (-2, -1] (EX.1), so G_2 < G_1 there, and on [-3, -2]
        both are +oo (KEPT FAILURE, extends FF.2/FG.4 below alpha = -1).  On [-3, -2] also G_3 < G_2 = +oo (G_3 finite for alpha > -4).
  FL.2 (THEOREM, certified arb).  For every n in {4, ..., 11} and every real alpha in [-3, -1]:  G_(n+1)(alpha) > G_n(alpha),
        with certified 3^n (G_(n+1) - G_n) >= mu_n (printed; 147.189 at n = 4 .. 202.998 at n = 11, min on [-5/4, -1]).  FF.1's method unchanged (FC.1 evaluator, acb.real_min over alpha-cells,
        Arb blocks [5^m, 5^(m+1)], m = -24..6; small t: t^-alpha <= 1 on t <= 1 for alpha < 0, so FB.1 still gives 2 eps/30;
        beyond 5^7: f_(n+1) >= 0 and FC.2's analytic tail, which needs 2^J + a0 > 0, J = min(n-1, 3), true for a0 >= -3, n >= 3).
  FL.3 (THEOREM, certified arb; KEPT FAILURE with witness, crossing located).  n = 3: G_4 - G_3 has exactly one zero beta_3 on [-3, -1],
        beta_3 in (-2.0752, -2.0750), simple; G_4 < G_3 on [-3, beta_3), G_4 > G_3 on (beta_3, -1].  Witness alpha = -5/2 (enclosure printed).
  FL.4 (THEOREM, certified arb; KEPT FAILURE with witness, crossing located).  n = 2: G_3 - G_2 has exactly one zero beta_2 on (-2, -1],
        beta_2 in (-1.1503, -1.1501), simple; G_3 < G_2 on (-2, beta_2), G_3 > G_2 on (beta_2, -1].  Witness alpha = -3/2 (enclosure printed).
        Method for FL.3/FL.4 = FG's: 'hi' upper bound on the left, 'lo' lower bound on the right, two point enclosures at the bracket ends,
        and d/dalpha >= m > 0 on an interval containing the bracket (tail beyond 5^7: (-ln t) t^-alpha (f_(n+1) - f_n) >= ln t t^-a1 f_n
        - ln t t^-a0 f_(n+1), f_n part an Arb lower bound on [5^7, 5^20], f_(n+1) part Arb on [5^7, 5^20] + analytic
        int_T^oo ln t C t^(-a0-1-2^J) = C T^-p (ln T/p + 1/p^2), C = 3^(n+1) 5^((J+1) 2^J), J = min(n, 3), p = a0 + 2^J).
  FL.5 (THEOREM, consequence with FF, FG, FH, FK.5(c)).  On real alpha in [-3, 1), G_n is strictly increasing in n >= k(alpha) and
        G_(k) <= G_(k-1) (or G_(k-1) = +oo), with k = 1 on (beta_c, 1), k = 2 on (beta_2, beta_c], k = 3 on (beta_3, beta_2], k = 4 on [-3, beta_3].
Functions on a graph, not a flux.  Nothing here is thrust.  No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations

import sys
import time
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0])

import gasket_fractional_corner_h_alpha_below_small_n as fc  # noqa: E402
import gasket_fractional_corner_h_alpha_monotone_n as ff  # noqa: E402

A_LO, A_HI = Fr(-3), Fr(-1)
N_POS = range(4, 12)
# n = 3: 'hi' on [-3, D3_LO], d/dalpha > 0 on [D3_LO, D3_HI] (bracket inside), 'lo' on [D3_HI, -1]
B3_LO, B3_HI = Fr(-20752, 10000), Fr(-20750, 10000)
D3_LO, D3_HI = Fr(-43, 20), Fr(-2)
W3 = Fr(-5, 2)
# n = 2: 'hi' on [-2, D2_LO], d/dalpha > 0 on [D2_LO, D2_HI], 'lo' on [D2_HI, -1]
B2_LO, B2_HI = Fr(-11503, 10000), Fr(-11501, 10000)
D2_LO, D2_HI = Fr(-6, 5), Fr(-11, 10)
W2 = Fr(-3, 2)
F_T = 20  # f_n, f_(n+1) integrated by Arb to 5^20 in the derivative tail


# ---------------- FL.1: exact rational polynomial checks (pure Python) ----------------
def _pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def _pscale(a, c):
    return [c * x for x in a]


def _pshift(a, c):
    """coefficients of a(c + u) in u (Horner with exact rationals)."""
    out = [Fr(0)]
    for x in reversed(a):
        out = _padd(_pmul(out, [Fr(c), Fr(1)]), [x])
    return out


def f_rational(n):
    """f_n = num/den as exact polynomials in t (FC's fn_eval: Z_0 = 5^-n t, P_n = prod (5/3)(Z+3)/(Z+5),
    1/R = 3 P_n + (t/2) 3^-n (1 + (3/5)^n P_n), f_n = 1/((1/R) 2 (5 + Z_(n-1))))."""
    Zn, Zd = [Fr(0), Fr(1, 5 ** n)], [Fr(1)]          # Z as Zn/Zd
    Pn, Pd = [Fr(1)], [Fr(1)]
    for k in range(n):
        Pn = _pmul(Pn, _pscale(_padd(Zn, _pscale(Zd, 3)), Fr(5, 3)))
        Pd = _pmul(Pd, _padd(Zn, _pscale(Zd, 5)))
        if k < n - 1:
            Zn, Zd = _pmul(Zn, _padd(Zn, _pscale(Zd, 5))), _pmul(Zd, Zd)
    c = Fr(1, 2 * 3 ** n)
    # 1/R = [3 Pn + c t (Pd + (3/5)^n Pn)] / Pd
    iRn = _padd(_pscale(Pn, 3), _pmul([Fr(0), c], _padd(Pd, _pscale(Pn, Fr(3, 5) ** n))))
    # f = Pd Zd / (iRn * 2 (5 Zd + Zn))
    num = _pmul(Pd, Zd)
    den = _pmul(iRn, _pscale(_padd(_pscale(Zd, 5), Zn), 2))
    return num, den


def _peval(a, t):
    return sum(x * t ** i for i, x in enumerate(a))


def fl1_checks():
    """(i) f_1 = 15/(2(t^2+35t+225)) identically; (ii) t^2 f_1 - 3 >= 0 for t >= 29; (iii) t^3 f_2 - 1000 >= 0 for t >= 150,
    each by: numerator - c*t^k*denominator shifted to t = T0 + u has all coefficients >= 0 (and den > 0 there likewise)."""
    num1, den1 = f_rational(1)
    ok = all(_peval(num1, Fr(t)) * 2 * (t * t + 35 * t + 225) == 15 * _peval(den1, Fr(t)) for t in range(0, 9))
    ok &= len(num1) <= 3 and len(den1) <= 4   # degree <= 2 / 3, so agreement at 9 points is an identity
    res = {"f1_identity": ok}
    for n, k, c, T0 in ((1, 2, 3, 29), (2, 3, 1000, 150)):
        num, den = f_rational(n)
        tk = [Fr(0)] * k + [Fr(1)]
        diff = _padd(_pmul(tk, num), _pscale(den, -c))
        sd, sn = _pshift(diff, T0), _pshift(den, T0)
        # sign of den: make both positive together
        if sn[-1] < 0:
            sd, sn = _pscale(sd, -1), _pscale(sn, -1)
        res[f"f{n}_lower"] = all(x >= 0 for x in sd) and all(x >= 0 for x in sn) and any(x > 0 for x in sn)
    return res


# ---------------- floats (CI sanity, non-rigorous) ----------------
def dG_float(n, a, N=4000, hexp=40):
    """Float (G_(n+1) - G_n, its alpha-derivative) by Simpson in log t on [1e-12, 5^hexp]."""
    import math
    import gasket_fractional_corner_h_alpha_rate as ey
    x0, x1 = math.log(1e-12), hexp * math.log(5)
    h = (x1 - x0) / N
    s = d = 0.0
    for i in range(N + 1):
        t = math.exp(x0 + i * h)
        w = 1 if i in (0, N) else (4 if i % 2 else 2)
        g = w * t ** (1 - a) * (ey.f_n(n + 1, t) - ey.f_n(n, t))
        s += g
        d += g * (-math.log(t))
    return s * h / 3, d * h / 3


# ---------------- arb: derivative lower bound on an alpha-cell ----------------
def dcore(n, a0, a1):
    from flint import arb
    A0, A1 = fc.q(a0), fc.q(a1)

    def F(z, analytic):
        g = fc.h_eval(n, z)[0] - fc.h_eval(n + 1, z)[0]
        lz = z.log()
        base = g * (-lz)
        return (base * (-A0 * lz).exp()).real_min(base * (-A1 * lz).exp(), analytic=analytic)

    tot = arb(0)
    for m in range(fc.EPS_EXP, fc.X_EXP):
        tot += fc._integ(F, arb(5) ** m, arb(5) ** (m + 1), fc.TOL)
    return tot


def dtail_lower(n, a0, a1):
    from flint import arb
    A0, A1 = fc.q(a0), fc.q(a1)
    J = min(n, 3)
    assert 2 ** J + a0 > 0

    def F1(z, analytic):
        return fc.fn_eval(n, z) * (-A1 * z.log()).exp() * z.log()

    def F2(z, analytic):
        return fc.fn_eval(n + 1, z) * (-A0 * z.log()).exp() * z.log()

    t1 = t2 = arb(0)
    for m in range(fc.X_EXP, F_T):
        t1 += fc._integ(F1, arb(5) ** m, arb(5) ** (m + 1), fc.TOL)
        t2 += fc._integ(F2, arb(5) ** m, arb(5) ** (m + 1), fc.TOL)
    T = arb(5) ** F_T
    p = A0 + 2 ** J
    C = arb(3) ** (n + 1) * arb(5) ** ((J + 1) * 2 ** J)
    an = C * T ** (-p) * (T.log() / p + 1 / (p * p))
    return t1.lower() - (t2 + an).upper()


def small_part(a1):
    """|int_0^eps (-ln t) t^-alpha (h_n - h_(n+1))| <= 2 int_0^eps |ln t| t^(1-a1)/30 (FB.1), p = 2 - a1."""
    from flint import arb
    eps = arb(5) ** fc.EPS_EXP
    p = 2 - fc.q(a1)
    return (2 * eps ** p * (-eps.log() + 1 / p) / (30 * p)).upper()


def dtask(args):
    _, n, a0, a1 = args
    fc.arb_env()
    t0 = time.time()
    val = (dcore(n, a0, a1) + dtail_lower(n, a0, a1) - small_part(a1)).lower()
    return "d", n, a0, a1, (val.str(30, radius=True), None), time.time() - t0


def task(args):
    if args[0] == "d":
        return dtask(args)
    kind, n, a0, a1 = args
    J = min(n - 1, 3)
    assert 2 ** J + a0 > 0 or kind == "hi"
    if kind == "hi":
        assert 2 ** min(n, 3) + a0 > 0
    return ff.task(args)


def split(a0, a1, k):
    return [a0 + (a1 - a0) * i / k for i in range(k + 1)]


def main() -> int:
    import multiprocessing as mp
    jobs, nlist, do_small = 6, list(N_POS), True
    for a in sys.argv[1:]:
        if a.startswith("--jobs="):
            jobs = int(a.split("=")[1])
        elif a.startswith("--n="):
            nlist = [int(x) for x in a.split("=")[1].split(",") if x]
        elif a == "--no-small":
            do_small = False
    t0 = time.time()
    print("Theorem FL: monotonicity in n for n <= 11 on real alpha in [-3,-1]. Functions on a graph, not a flux, not thrust.", flush=True)
    fails = []

    def check(ok, msg):
        print(("  ok   " if ok else "  FAIL ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    r = fl1_checks()
    check(r["f1_identity"], "FL.1: f_1 = 15/(2(t^2 + 35t + 225)) exactly (rational identity)")
    check(r["f1_lower"], "FL.1: t^2 f_1 >= 3 for t >= 29 (exact shifted-coefficient check), so H_1(alpha) = +oo for alpha <= -1")
    check(r["f2_lower"], "FL.1: t^3 f_2 >= 1000 for t >= 150 (exact shifted-coefficient check), so H_2(alpha) = +oo for alpha <= -2")
    check(all(fc.small_t_ok(n) for n in range(1, 13)), "FB.1 small-t constants n = 1..12 (t^-alpha <= 1 on t <= 1 for alpha < 0)")
    check(D3_LO < B3_LO < B3_HI < D3_HI and A_LO < W3 < D3_LO and D2_LO < B2_LO < B2_HI < D2_HI and Fr(-2) < W2 < D2_LO,
          "bracket layout: witness < derivative interval containing (B_LO, B_HI)")
    fc.arb_env()
    from flint import arb

    pending = []
    for n in nlist:
        pending += [("lo", n, a, b) for a, b in zip(split(A_LO, A_HI, 8), split(A_LO, A_HI, 8)[1:])]
    if do_small:
        g = split(A_LO, D3_LO, 4); pending += [("hi", 3, a, b) for a, b in zip(g, g[1:])]
        g = split(D3_LO, D3_HI, 3); pending += [("d", 3, a, b) for a, b in zip(g, g[1:])]
        g = split(D3_HI, A_HI, 4); pending += [("lo", 3, a, b) for a, b in zip(g, g[1:])]
        g = split(Fr(-2), D2_LO, 4); pending += [("hi", 2, a, b) for a, b in zip(g, g[1:])]
        g = split(D2_LO, D2_HI, 2); pending += [("d", 2, a, b) for a, b in zip(g, g[1:])]
        g = split(D2_HI, A_HI, 2); pending += [("lo", 2, a, b) for a, b in zip(g, g[1:])]
        pending += [("pt", 3, x, x) for x in (W3, B3_LO, B3_HI)] + [("pt", 2, x, x) for x in (W2, B2_LO, B2_HI)]
    done, pts, depth = [], {}, 0
    with mp.Pool(jobs) as pool:
        while pending and depth < 9:
            nxt = []
            for kind, n, a0, a1, out, dt in pool.imap_unordered(task, pending):
                fc.arb_env()
                lo, hi = (None if x is None else arb(x) for x in out)
                tag = f"n={n} [{float(a0):.5f}, {float(a1):.5f}]"
                if kind == "lo":
                    ok = bool(lo > 0)
                    print(f"   {tag}: 3^n (G_(n+1) - G_n) >= {(lo * 3 ** n).str(6, radius=False)}  ({'ok' if ok else 'split'}, {dt:.0f}s, t={time.time() - t0:.0f}s)", flush=True)
                elif kind == "hi":
                    ok = bool(hi < 0)
                    print(f"   {tag}: 3^n (G_(n+1) - G_n) <= {(hi * 3 ** n).str(6, radius=False)}  ({'ok' if ok else 'split'}, {dt:.0f}s, t={time.time() - t0:.0f}s)", flush=True)
                elif kind == "d":
                    ok = bool(lo > 0)
                    print(f"   {tag}: d/dalpha (G_(n+1) - G_n) >= {lo.lower().str(6, radius=False)}  ({'ok' if ok else 'split'}, {dt:.0f}s, t={time.time() - t0:.0f}s)", flush=True)
                else:
                    ok = True
                    pts[(n, a0)] = (lo, hi)
                    print(f"   point n={n}, alpha={float(a0)}: G_(n+1) - G_n in [{lo.str(10, radius=False)}, {hi.str(10, radius=False)}]  ({dt:.0f}s)", flush=True)
                if ok:
                    done.append((kind, n, a0, a1, lo, hi))
                else:
                    m = (a0 + a1) / 2
                    nxt += [(kind, n, a0, m), (kind, n, m, a1)]
            pending, depth = nxt, depth + 1
    check(not pending, f"all cells certified (adaptive depth {depth})")

    def covered(kind, n, lo, hi):
        iv = sorted((d[2], d[3]) for d in done if d[0] == kind and d[1] == n)
        x = lo
        for a, b in iv:
            if a <= x:
                x = max(x, b)
        return x >= hi

    for n in nlist:
        ok = covered("lo", n, A_LO, A_HI)
        mn = min((d[4] * 3 ** n) for d in done if d[0] == "lo" and d[1] == n) if ok else None
        check(ok, f"FL.2: n = {n}: G_{n + 1} > G_{n} for every real alpha in [-3, -1]" + (f"; 3^n (G_(n+1) - G_n) >= {mn.str(6, radius=False)}" if ok else ""))
    if do_small:
        for n, (Alo, Dlo, Blo, Bhi, Dhi, Wt) in ((3, (A_LO, D3_LO, B3_LO, B3_HI, D3_HI, W3)), (2, (Fr(-2), D2_LO, B2_LO, B2_HI, D2_HI, W2))):
            okh = covered("hi", n, Alo, Dlo)
            okd = covered("d", n, Dlo, Dhi)
            okl = covered("lo", n, Dhi, A_HI)
            okb = (n, Blo) in pts and (n, Bhi) in pts and bool(pts[(n, Blo)][1] < 0) and bool(pts[(n, Bhi)][0] > 0)
            okw = (n, Wt) in pts and bool(pts[(n, Wt)][1] < 0)
            md = min(d[4] for d in done if d[0] == "d" and d[1] == n) if okd else None
            ml = min(d[4] * 3 ** n for d in done if d[0] == "lo" and d[1] == n) if okl else None
            mh = max(d[5] * 3 ** n for d in done if d[0] == "hi" and d[1] == n) if okh else None
            lab = "FL.3" if n == 3 else "FL.4"
            check(okh, f"{lab}: n = {n}: G_{n + 1} < G_{n} on [{Alo}, {Dlo}]" + (f"; 3^n (G_(n+1) - G_n) <= {mh.str(6, radius=False)}" if okh else ""))
            check(okd, f"{lab}: n = {n}: d/dalpha (G_(n+1) - G_n) > 0 on [{Dlo}, {Dhi}]" + (f"; >= {md.lower().str(6, radius=False)}" if okd else ""))
            check(okl, f"{lab}: n = {n}: G_{n + 1} > G_{n} on [{Dhi}, -1]" + (f"; 3^n (G_(n+1) - G_n) >= {ml.str(6, radius=False)}" if okl else ""))
            check(okb, f"{lab}: n = {n}: G_(n+1) - G_n < 0 at {float(Blo)}, > 0 at {float(Bhi)}, so exactly one simple zero beta_{n} in ({float(Blo)}, {float(Bhi)})")
            check(okw, f"{lab} KEPT FAILURE witness: G_{n + 1}({Wt}) - G_{n}({Wt}) < 0" + (f", in [{pts[(n, Wt)][0].str(10, radius=False)}, {pts[(n, Wt)][1].str(10, radius=False)}]" if okw else ""))
    print(f"elapsed {time.time() - t0:.1f}s", flush=True)
    if fails:
        print(f"{len(fails)} FAILED")
        return 1
    print("all FL checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
