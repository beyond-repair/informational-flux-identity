#!/usr/bin/env python3
"""Theorem FI: the second-order term of the alpha-weighted refinement limit, in closed form, on the whole half-plane Re alpha < 1
(FH's kept limits 'alpha < -1 and complex alpha open', 'no closed form of V or of the next-order term', 'U - L does not shrink with n';
FB's kept limit 'Re alpha < -1 not treated'; EW's open item 'the next term of 3^n H_n(0)').

Setting (FB/FH): G_n = rho^-n H_n = int t^-alpha f_n, W(alpha)/2 = int t^-alpha f, D_n = W/2 - G_n, V(alpha) = (1/2) int t^(1-alpha) f R,
f = R/(2(5+psi(t/5))) = 1/(6 P (5+psi(t/5))), u_j = 5^-j t, l = log g, g(y) = (5/3)(y+3)/(y+5).
FB.1: f_n/f = e^Delta/(1+E), E = (t/6)3^-n(1/P_n + (3/5)^n), Delta = log(P/P_n) + log((5+psi(t/5))/(5+psi_(n-1)(t/5))) >= 0.

  FI.1 (DERIVED; n-free dominator, prose proof, float sanity only).  On t <= 3^n:  5^n Delta(t) <= B(t) := t [ kap M (c* log5+(t) + 1)/10 + e^0.1 kap/60 + e^0.1/30 ],
     M = max(1,t)^log5(2): elasticity e(y) = 2y/((y+3)(y+5)) <= min(c*, 2y/15); FB.1's log(psi/psi_m)(u) <= (5^-m u/10) kap max(1,u)^gam;
     at most log5+(t) indices with u_j >= 1; sum_(u_j<1) psi(u_j) <= e^0.1 * 5/4; j > n tail <= e^0.1 t/30; second factor <= kap M t/10.
     (FB.1's Lam_n carried c* n, which is not n-free.)
  FI.2 (DERIVED; pointwise limit, prose proof; mpmath checks at 5 points).  For fixed t > 0:  5^n Delta(t) -> Q(t) = -(t^2/20) f'(t)/f(t) + t/30.
     psi_m(u) = psi(5^m phi(5^-m u)) (Koenigs, phi = psi^-1), phi(x) = x - x^2/20 + O(x^3) (EV.1), so 5^m(psi(u) - psi_m(u)) -> psi'(u)u^2/20;
     Tannery with FI.1's termwise bound; sum_j u_j (l o psi)'(u_j) = t (log P)'; 5^n sum_(j>n) l(psi(u_j)) -> t/30.
  FI.3 (DERIVED; second-order term, dominated-convergence proof not machine-checked).  For every complex alpha with Re alpha < 1:
        (5/3)^n [ 3^n (W(alpha)/2 - rho^-n H_n(alpha)) - V(alpha) ] -> V2(alpha) := (2 + 3 alpha) W(alpha - 1) / 120,
     i.e.  W/2 - rho^-n H_n = V 3^-n + V2 5^-n + o(5^-n).  Proof: (5/3)^n[3^n(f-f_n)/f - tR/2] = t/6 + T2 - T3 - T4,
     0 <= T2 <= 3^-n (t/2) R e^0.24 5^n Delta, 0 <= T3 <= (5/9)^n t^2/9, T4 = 5^n(e^Delta-1)/(1+E) -> Q; dominator f(t/6 + t^2/9 + 1.5 B) t^-a;
     beyond 3^n the EY.3/EZ tail is o(1) after the factor (5/3)^n 3^n; limit int t^-alpha [(2/15) t f + (t^2/20) f'] and integration by parts.
     In particular 3^n D_n -> V on all of Re alpha < 1 (FB.3 had -1 <= Re alpha < 1).
  FI.4 (DERIVED from FI.3 + THEOREM for the three Arb enclosures).  Real alpha: W(alpha-1) > 0, so for alpha != -2/3 the gap 3^n D_n - V has exact order (3/5)^n and,
     for all n >= n0(alpha), the sign of 2 + 3 alpha; D_n > 0 and G_(n+1) > G_n for n >= n1(alpha), every real alpha < 1 (incl. alpha < -1).
     Certified (arb, this script): V2(0) = W(-1)/60, V2(-1) = -W(-2)/120, V2(1/2) = 7 W(-1/2)/240.
  FI.5 (OBSERVED).  mpmath quadrature of (5/3)^n (3^n D_n - V) at real and complex alpha, n <= 40, matches V2.
Functions on a graph, not a flux.  Nothing here is thrust.  No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations

import math
import os
import sys
import time
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0])

import gasket_fractional_corner_h_alpha_rate as ey  # noqa: E402
import gasket_fractional_corner_h_alpha_sharp_rate as fb  # noqa: E402

CS = 4 - math.sqrt(15)
KAP = math.exp(math.exp(0.1) / 4)
GAM = math.log(2) / math.log(5)


def V2_coef(a):
    """exact coefficient of int t^(1-alpha) f in V2: 2/15 - (2 - alpha)/20 (= (2 + 3 alpha)/60)."""
    return Fr(2, 15) - (2 - a) / Fr(20)


def B_float(t):
    M = max(1.0, t) ** GAM
    l5 = max(0.0, math.log(t) / math.log(5))
    return t * (KAP * M * (CS * l5 + 1) / 10 + math.exp(0.1) * KAP / 60 + math.exp(0.1) / 30)


def delta5n_float(n, t):
    E, Delta, Lam, ratio, P = fb.split_float(n, t)
    return 5.0 ** n * Delta


def dlogf_float(t, h=1e-5):
    return (math.log(ey.f_inf(t * (1 + h))) - math.log(ey.f_inf(t * (1 - h)))) / (2 * t * h)


def Q_float(t):
    return -(t * t / 20) * dlogf_float(t) + t / 30


def ibp_float(a, N=3000, lo=1e-12, hi=5.0 ** 8):
    """float: int t^-a [(2/15) t f + (t^2/20) f'] and ((2+3a)/60) int t^(1-a) f = (2+3a) W(a-1)/120."""
    x0, x1 = math.log(lo), math.log(hi)
    h = (x1 - x0) / N
    lhs = rhs = 0.0
    for i in range(N + 1):
        t = math.exp(x0 + i * h)
        w = (1 if i in (0, N) else (4 if i % 2 else 2)) * t
        f = ey.f_inf(t)
        fp = f * dlogf_float(t) if f > 0 else 0.0
        lhs += w * t ** (-a) * ((2 / 15) * t * f + t * t / 20 * fp)
        rhs += w * t ** (1 - a) * f
    lhs, rhs = lhs * h / 3, rhs * h / 3
    return lhs, (2 + 3 * a) / 60 * rhs


# ---------------- mpmath (OBSERVED) ----------------
def mp_setup(dps=70):
    import mpmath as mp
    mp.mp.dps = dps

    def p(y):
        return y * (y + 5)

    def psi(u):
        if u == 0:
            return mp.mpf(0)
        k, v = 0, u
        while v > mp.mpf(10) ** -25:
            v /= 5
            k += 1
        y = v + v * v / 20
        for _ in range(k):
            y = p(y)
        return y

    def g(y):
        return mp.mpf(5) / 3 * (y + 3) / (y + 5)

    def P_inf(t):
        s, j = mp.mpf(0), 1
        while True:
            u = t / mp.mpf(5) ** j
            s += mp.log(g(psi(u)))
            if u < mp.mpf(10) ** -40:
                break
            j += 1
        return mp.exp(s)

    def Pn_z(n, t):
        s = t / mp.mpf(5) ** n
        Pn, z = mp.mpf(1), s
        for k in range(n):
            Pn *= g(z)
            if k < n - 1:
                z = p(z)
        return Pn, z

    return mp, psi, P_inf, Pn_z


def mp_pointwise(ts, ns):
    """5^n Delta(t) (exact FB.1 split, 70 digits) against Q(t) = -(t^2/20)(log f)' + t/30 (log f differentiated numerically)."""
    mp, psi, P_inf, Pn_z = mp_setup()

    def logf(t):
        return -mp.log(6 * P_inf(t) * (5 + psi(t / 5)))

    out = []
    for t in ts:
        t = mp.mpf(t)
        Q = -(t * t / 20) * mp.diff(logf, t) + t / 30
        P, y1 = P_inf(t), psi(t / 5)
        row = []
        for n in ns:
            Pn, z = Pn_z(n, t)
            D = mp.log(P / Pn) + mp.log((5 + y1) / (5 + z))
            row.append(float(mp.mpf(5) ** n * D))
        out.append((float(t), float(Q), row))
    return out


def mp_observed(alphas, ns, N=800):
    """(5/3)^n (3^n D_n - V) by Simpson in log t on [1e-20, 5^9] (non-rigorous), with V2 = (2+3a) W(a-1)/120 on the same grid."""
    mp, psi, P_inf, Pn_z = mp_setup()
    x0, x1 = mp.log(mp.mpf(10) ** -20), mp.log(mp.mpf(5) ** 9)
    h = (x1 - x0) / N
    acc = {(a, n): 0 for a in alphas for n in ns}
    Vacc = {a: 0 for a in alphas}
    Wacc = {a: 0 for a in alphas}
    for i in range(N + 1):
        t = mp.exp(x0 + i * h)
        wgt = (1 if i in (0, N) else (4 if i % 2 else 2)) * t
        P = P_inf(t)
        R = 1 / (3 * P)
        f = R / (2 * (5 + psi(t / 5)))
        for n in ns:
            Pn, z = Pn_z(n, t)
            fn = 1 / ((3 * Pn + t / 2 * mp.mpf(3) ** -n * (1 + (mp.mpf(3) / 5) ** n * Pn)) * 2 * (5 + z))
            d = mp.mpf(3) ** n * (f - fn)
            for a in alphas:
                acc[(a, n)] += wgt * t ** (-a) * d
        for a in alphas:
            Vacc[a] += wgt * t ** (1 - a) * f * R / 2
            Wacc[a] += wgt * 2 * t ** (1 - a) * f
    res = []
    for a in alphas:
        V, Wm1 = Vacc[a] * h / 3, Wacc[a] * h / 3
        V2 = (2 + 3 * a) * Wm1 / 120
        rows = [(n, (acc[(a, n)] * h / 3 - V) * (mp.mpf(5) / 3) ** n) for n in ns]
        res.append((a, V, V2, rows))
    return mp, res


def main() -> int:
    t0 = time.time()
    print("Theorem FI: second-order term (2+3a)W(a-1)/120 of 3^n D_n - V on Re alpha < 1. Functions on a graph, not a flux, not thrust.", flush=True)
    fails = []

    def check(ok, msg):
        print(("  ok   " if ok else "  FAIL ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    # FI.3 algebra (exact rationals)
    check(all(V2_coef(Fr(k, 7)) == (2 + 3 * Fr(k, 7)) / Fr(60) for k in range(-40, 7)), "FI.3: 2/15 - (2-a)/20 = (2+3a)/60 (exact, 47 rationals); t/6 - t/30 = 2t/15")
    check(Fr(1, 2) * Fr(1, 3) * Fr(127, 100) < 1 and (1 + Fr(3, 5)) ** 2 / 36 <= Fr(1, 9), "FI.3 dominator constants: (1/2)(1/3)e^0.24 < 1, (1+3/5)^2/36 <= 1/9")
    check(math.exp(0.24) < 1.2713 and math.exp(0.24) < 1.5, "e^0.24 < 1.2713 <= 1.5 (FB.2: Delta <= Lam_n <= 0.2374 on t <= 3^n, n >= 9)")

    # FI.1 float sanity: 5^n Delta <= B on t <= 3^n
    worst = 0.0
    for n in range(6, 13):
        for k in range(-60, int(4 * n * math.log(3) / math.log(5)) + 1):
            t = 5.0 ** (k / 4)
            if t > 3.0 ** n:
                break
            worst = max(worst, delta5n_float(n, t) / B_float(t))
    check(worst < 1, f"FI.1 float: max 5^n Delta / B over n = 6..12, t in [5^-15, 3^n] = {worst:.4f} < 1")

    # FI.2 pointwise limit (mpmath, OBSERVED as numerics of a proved limit)
    pw = mp_pointwise([0.1, 1, 10, 100, 1000], [10, 20, 30])
    for t, Q, row in pw:
        rel = abs(row[-1] - Q) / Q
        print(f"   t = {t:g}: Q = {Q:.12g}; 5^n Delta at n = 10, 20, 30: " + ", ".join(f"{v:.12g}" for v in row) + f"  (rel {rel:.1e})", flush=True)
        check(rel < 1e-8 and row[-1] <= B_float(t), f"FI.2 t = {t:g}: 5^30 Delta within 1e-8 of Q and <= B")

    # FI.3 integration by parts (float)
    for a in (-2.0, -1.0, 0.0, 0.5, 0.9):
        lhs, rhs = ibp_float(a)
        check(abs(lhs - rhs) <= 1e-6 * abs(rhs) + 1e-12, f"FI.3 IBP float alpha = {a}: int t^-a[(2/15)tf + (t^2/20)f'] = {lhs:.10g} vs (2+3a)W(a-1)/120 = {rhs:.10g}")

    # FI.4 certified V2 values (arb, FB's W_cert)
    from flint import arb as A, ctx
    ctx.prec = 128
    ev, acb, arb, RY, psi = fb.arb_setup()
    certs = {}
    for b in (Fr(-2), Fr(-1), Fr(-1, 2)):
        lo, hi = fb.W_cert(acb, arb, RY, psi, b)
        certs[b] = (lo, hi)
        print(f"   W({b}) in [{lo.str(22, radius=False)}, {hi.str(22, radius=False)}]  ({time.time() - t0:.0f}s)", flush=True)
    for a, b in ((Fr(0), Fr(-1)), (Fr(-1), Fr(-2)), (Fr(1, 2), Fr(-1, 2))):
        c = (2 + 3 * a) / Fr(120)
        cb = arb(c.numerator) / c.denominator
        lo, hi = certs[b]
        e1, e2 = cb * lo, cb * hi
        lo2, hi2 = (e1, e2) if c > 0 else (e2, e1)
        print(f"   V2({a}) = ({c}) W({b}) in [{lo2.lower().str(20, radius=False)}, {hi2.upper().str(20, radius=False)}]", flush=True)
    check(bool(certs[Fr(-1)][0] < A("71.79566867531049320")) and bool(certs[Fr(-1)][1] > A("71.79566867531049319")), "W(-1) re-enclosure meets EX.3")
    check(bool(certs[Fr(-2)][0] < A("11291.833485486411374052")) and bool(certs[Fr(-2)][1] > A("11291.833485486411374052")), "W(-2) re-enclosure meets FA.4")

    # FI.5 OBSERVED
    full = os.environ.get("FI_FULL") == "1"
    alphas = ["0", "-1", "-0.6666666666666666666666666666666666667", "-3", "0.5", "0.3+2j", "-1.5+1j"] if full else ["0", "-1"]
    ns = [12, 20, 30, 40] if full else [20, 30]
    mp, res = mp_observed([mp_setup()[0].mpmathify(x) for x in alphas], ns, N=800 if full else 400)
    for a, V, V2, rows in res:
        print(f"   alpha = {mp.nstr(a, 6)}: V ~ {mp.nstr(V, 12)}, V2 = (2+3a)W(a-1)/120 ~ {mp.nstr(V2, 12)}", flush=True)
        for n, x in rows:
            print(f"      n = {n}: (5/3)^n (3^n D_n - V) ~ {mp.nstr(x, 12)}   minus V2 ~ {mp.nstr(x - V2, 4)}", flush=True)
        if abs(V2) > 1e-20:
            check(abs(rows[-1][1] - V2) <= 1e-4 * abs(V2), f"FI.5 alpha = {mp.nstr(a, 6)}: observed second-order coefficient within 1e-4 of V2")
    print(f"elapsed {time.time() - t0:.1f}s", flush=True)
    if fails:
        print(f"{len(fails)} FAILED")
        return 1
    print("all FI checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
