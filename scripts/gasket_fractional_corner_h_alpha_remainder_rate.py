#!/usr/bin/env python3
"""Theorem FK: an explicit, certified remainder for Theorem FI's second-order term, and the third-order term
(FI's kept limits: 'FI.1-FI.3 are prose dominated-convergence proofs, not machine-checked', 'no explicit n0 and no rate for the o(5^-n)
remainder', 'alpha = -2/3 not analysed to next order'; FH's kept limit 'alpha < -1 open').

Setting (FB/FI): D_n(alpha) = W(alpha)/2 - G_n(alpha) = int t^-alpha (f - f_n), V(alpha) = (1/2) int t^(1-alpha) f R,
V2(alpha) = (2+3 alpha) W(alpha-1)/120, f = R/(2(5+psi(t/5))), R = 1/(3P), P = prod_(j>=1) g(psi(x_j)), x_j = 5^-j t, g(y) = (5/3)(y+3)/(y+5),
psi_m(u) = p^m(5^-m u), p(y) = y(y+5).  FB.1 (THEOREM): f_n/f = e^Delta/(1+E), E = (t/6)3^-n(1/P_n + (3/5)^n), Delta = Delta1 + Delta2 >= 0,
Delta1 = log(P/P_n), Delta2 = log((5+psi(x_1))/(5+psi_(n-1)(x_1))).  New third-order coefficient:
        V3(alpha) := -(1/4) int_0^oo t^(2-alpha) f R^2 dt = -(1/8) int_0^oo t^(2-alpha) R^3/(5+psi(t/5)) dt  (< 0 for real alpha).
Constants: kap = exp(e^0.1/4), c* = 4 - sqrt15, gam = log5(2) < 1/2, M(t) = max(1,t)^gam, v = 5^-n t.

  FK.1 (THEOREM; Koenigs ratio lemma, exact algebra + rational polynomial checks below).  Write a = log psi, a_m = log psi_m,
     H_m(u) = 5^m (a(u) - a_m(u)) >= 0 and K(u) = u^2 psi'(u)/(20 psi(u)) = (u/20) Pi(u), Pi = u psi'/psi = prod_(i>=1)(1 + psi(5^-i u)/(psi(5^-i u)+5))
     (from psi(5u) = p(psi(u))), so K(u) <= (u kap/20) M(u) by FB.1's Pi <= kap M.  With pi(s) = s + log(e^s + 5) (a(5u) = pi(a(u)),
     a_(m+1)(5u) = pi(a_m(u))): H_(m+1)(5u) = 5 pi'(xi) H_m(u), K(5u) = 5 pi'(a(u)) K(u), 1 <= pi' <= 2, 0 <= pi'' <= 1/4, so
        r_m := H_m/K = r_0(w) prod_(i<m) phi_i,  w = 5^-m u,  1 - (1/4) 5^-i H_i(5^i w) <= phi_i <= 1.
     (S) For 0 < w <= 1/100: 1 - w/10 <= r_0(w) = 20 log(psi(w)/w)/(w Pi(w)) <= 1 (EV.1's 0 <= a_k <= 20^(1-k); checked as exact rational
     polynomial inequalities).  Hence, whenever w = 5^-m u <= 1/100:
        0 <= K(u) - H_m(u) <= K(u) delta_m(u),   delta_m(u) = w/10 + (w kap/80)(m + M(u)).
  FK.2 (THEOREM; pointwise rate of FI.2).  For every n >= 1 and 0 < t <= 5^n/100 (v <= 1/100; e.g. t <= 3^n, n >= 10), Q = -(t^2/20) f'/f + t/30:
        5^n Delta <= B1 := (t kap/20)(c* n + (1+c*) M) + (1001/1000) t/30,
        |5^n Delta - Q| <= A4 := c*(t kap/20)(n+M) dbar + (c*/2) 5^-n (t kap/20)^2 (n + M^2/3) + (t kap/20) M dbar
                              + 5^(2-n) (t kap/100)^2 M^2/8 + ct t^2 5^-n,   dbar = v(1/10 + kap(n+M)/80),  ct = 0.0356/24 + (2/15)(1.0003)/80.
     Proof: Delta1 = sum_(j<=n) [l~(a(x_j)) - l~(a_(n-j)(x_j))] + sum_(j>n) l(psi(x_j)), l~(s) = log g(e^s) with 0 <= l~' = e(y) <= c*,
     |l~''| = e|15-y^2|/(y^2+8y+15) <= c*; Delta2 the same with L~(s) = log(5+e^s), 0 <= L~' <= 1, 0 <= L~'' <= 1/4; Q = sum_(j>=1) 5^j l~'K(x_j)
     + 5 L~' K(x_1) + t/30 (termwise derivative of log P).  Taylor at a: each term is l~'(a)(H - K) - 5^-m l~''(xi) H^2/2, FK.1 with w = v
     for every j, sum_(j<=n) M(5^-j t) <= n + M(t), sum M^2 <= n + M(t)^2/3; j > n: x_j <= 1/500, |l(y) - 2y/15| <= (8/225) y^2, psi(x) <= x(1+x/19).
  FK.3 (THEOREM, arb; the explicit remainder).  For every n >= 12, every cell [a0,a1] of width 1/4 in [-3,1), and every complex alpha with
     a0 <= Re alpha <= a1, Re alpha < 1:
        | (5/3)^n (3^n D_n(alpha) - V(alpha)) - V2(alpha) | <= C3[a0,a1] (5/9)^n,
     C3 printed below (163.98 on [0,1/4], 62672 on [-1,-3/4], 5.76e10 on [-3,-11/4]; within 10% of W(a0-2)/72).  Proof: (5/3)^n (3^n D_n - V) - V2 = int t^-alpha f (X_n - X)
     exactly, X_n = (5/3)^n[3^n(1 - f_n/f) - tR/2], X = 2t/15 + (t^2/20) f'/f (FI.3's integration by parts, boundary terms vanish for Re alpha < 2);
     X_n - X = A1 - A2 - A3 - (5^n Delta - Q), A1 = (5/3)^n (tR/2)(e^Delta1 - 1) <= 3^-n (t/6) B1 e^Lam, A2 = (5/9)^n (3^n E)^2/(1+E)
     <= (5/9)^n (t/6)^2 (1+(3/5)^n)^2, |A3| <= 5^-n B1^2 e^Lam/2 + 3^-n (t/6)(1+(3/5)^n) B1, Lam = 5^-n B1(3^n) (decreasing in n);
     t^2 M^k integrated against t^-a f by W: M <= 1 + t^(1/2), M^2 <= 1 + t, W(b) decreasing for b <= 0 (EX.2), so W(a0 - c) bounds the cell.
     Beyond T_n = 3^n: |f - f_n|, f <= 1/(6(5+z)), z = psi_(n-1)(t/5) >= ((t/T) y_T)^(2^J), y_T = p^(n-1-J)(T 5^-n) (p(ly) >= l p(y), p(w) >= w^2),
     |X| <= 2t/15 + Q, Q <= t[1/30 + (kap/20)((1+c*) M + e^0.1/6)], t^-a <= t^3: tail <= (S_n/6) T^6 y_T^(-2^J)/(2^J - 6).
     All (5/9)^-n-normalised pieces are products of decreasing sequences for n >= 12, so the n = 12 value bounds every n >= 12 (checked n <= 40).
  FK.4 (THEOREM, arb; third-order term).  Same cells, n >= 12:
        | (5/3)^n (3^n D_n - V) - V2 - (5/9)^n V3 | <= C4[a0,a1] n 3^-n,
     i.e. W/2 - G_n = V 3^-n + V2 5^-n + V3 9^-n + O(n 15^-n).  (A2 = (5/9)^n (tR/2)^2 + A2', |A2'| <= (5/9)^n [(t/6)(5^-n t b e^Lam + (3/5)^n)(t/6)(2+(3/5)^n)
     + (t/6)^3 (1+(3/5)^n)^3 3^-n], b = B1/t.)  V3 enclosed by arb at alpha = -2/3, 0, -1.
  FK.5 (THEOREM, consequences of FK.3/FK.4 with arb lower bounds).
     (a) sign: for real alpha in a cell and n >= 12 with |2+3alpha| W(a1-1)/120 > C3 (5/9)^n, sign(3^n D_n - V) = sign(2 + 3 alpha); the first such n
         per cell is printed (cells away from -2/3); on the cell [-3/4,-1/2] it holds for |alpha + 2/3| > eta_n = 40 C3 (5/9)^n / W(-3/2).
     (b) alpha = -2/3 exactly: V2 = 0 and 3^n D_n - V = 3^-n V3(-2/3) + O(n 5^-n) with V3(-2/3) < 0 certified, so 3^n D_n < V for every n >= n_* = 13.
     (c) monotonicity for alpha < -1: for every n >= 12 and real alpha in [-3,-1], G_(n+1) - G_n = 3^-n[(2/3)V + e_n - e_(n+1)/3] >= m 3^-n > 0,
         e_n = 3^n D_n - V, using |e_n| <= (3/5)^n(|V2| + C3 (5/9)^n) and V >= FB's split lower bound (V_piece_lower) per cell.
  FK.6 (OBSERVED, mpmath, not part of any proof).  Pointwise (9/5)^n (X_n - X) -> -(tR/2)^2 and the FK.2/FK.3 pointwise bound dominates |X_n - X|;
     Simpson quadrature: (9/5)^n [(5/3)^n (3^n D_n - V) - V2] approaches V3 at alpha = 0 and alpha = -2/3.
KEPT LIMITS: constants are far from sharp (A2 loses the factor P^-2: C3 ~ W(a-2)/72 vs |V3| ~ W(a-2)/72 * E[R^2]); n >= 12 only (n <= 11 not covered
for alpha < -1); Re alpha in [-3,1) only.  Functions on a graph, not a flux.  Nothing here is thrust.  No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations

import math
import os
import sys
import time
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0])

N0 = 12
ALO = Fr(-3)
CELLS = [(Fr(-3) + Fr(k, 4), Fr(-3) + Fr(k + 1, 4)) for k in range(16)]  # [-3, 1)
W_SHIFTS = (Fr(2), Fr(5, 2), Fr(3), Fr(7, 2), Fr(4))
VMAX = Fr(1, 100)


# ---------------- FK.1 (S): exact rational polynomial inequalities ----------------
def _pmul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def _padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def _positive_on(p, vmax):
    """p(v) = sum c_k v^k with c_0 = 0: p > 0 on (0, vmax] if c_1 > sum_{k>=2} |c_k| vmax^(k-1)."""
    assert p[0] == 0
    return p[1] > sum(abs(c) * vmax ** (k - 1) for k, c in enumerate(p) if k >= 2)


def lemma_S_ok(vmax=VMAX):
    """r_0(w) <= 1 and r_0(w) >= 1 - w/10 on (0, vmax], from psi(w)/w = 1 + w/20 + w^2/1200 + th w^3, psi'(w) = 1 + w/10 + w^2/400 + th' w^3,
    0 <= th <= thb = 20^-3/(1-y), 0 <= th' <= thb' = 20^-3 (4/(1-y) + y/(1-y)^2), y = vmax/20 (EV.1: 0 <= a_k <= 20^(1-k), a_3 = 1/1200)."""
    y = vmax / 20
    thb = Fr(1, 8000) / (1 - y)
    thb2 = Fr(1, 8000) * (4 / (1 - y) + y / (1 - y) ** 2)
    # upper: 20 s (s-1)/w <= psi'  <=  (1 + w/20 + w^2/1200 + thb w^3)(1 + w/60 + 20 thb w^2) <= 1 + w/10
    U = _pmul([1, Fr(1, 20), Fr(1, 1200), thb], [1, Fr(1, 60), 20 * thb])
    up_ok = _positive_on(_padd([1, Fr(1, 10)], [-c for c in U]), vmax)
    # lower: 20 s log s >= w (1 + w/20)(1 + w/60)(1 - w/40 - w^2/2400 - thb w^3/2) >= (1 - w/10) w (1 + w/10 + w^2/400 + thb' w^3)
    L = _pmul(_pmul([1, Fr(1, 20)], [1, Fr(1, 60)]), [1, Fr(-1, 40), Fr(-1, 2400), -thb / 2])
    Rr = _pmul([1, Fr(-1, 10)], [1, Fr(1, 10), Fr(1, 400), thb2])
    lo_ok = _positive_on(_padd(L, [-c for c in Rr]), vmax)
    return up_ok and lo_ok


def psi_coeff_ok(M=40):
    import gasket_fractional_corner_h_zero_rate_constant as ev
    a = ev.psi_coeffs(M)
    return a[2] == Fr(1, 20) and a[3] == Fr(1, 1200) and all(0 <= a[k] <= Fr(1, 20 ** (k - 1)) for k in range(2, M + 1))


# ---------------- float helpers (CI sanity; not part of the proof) ----------------
KAP = math.exp(math.exp(0.1) / 4)
CS = 4 - math.sqrt(15)
GAM = math.log(2) / math.log(5)
CT = 0.0356 / 24 + (2 / 15) * 1.0003 / 80


def psi_f(u):
    import gasket_fractional_corner_h_alpha_rate as ey
    return ey.psi(u)


def psim_f(m, u):
    import gasket_fractional_corner_h_alpha_rate as ey
    return ey.psi_m(m, u)


def Pi_f(u):
    s, i = 1.0, 1
    while True:
        y = psi_f(u / 5.0 ** i)
        s *= 1 + y / (y + 5)
        if u / 5.0 ** i < 1e-18:
            return s
        i += 1


def K_f(u):
    return u / 20 * Pi_f(u)


def H_f(m, u):
    return 5.0 ** m * (math.log(psi_f(u)) - math.log(psim_f(m, u)))


def delta_f(m, u):
    w = u / 5.0 ** m
    return w / 10 + w * KAP / 80 * (m + max(1.0, u) ** GAM)


def Q_f(t):
    """Q = sum_j 5^j e(psi(x_j)) K(x_j) + 5 (y/(5+y)) K(x_1) + t/30 (FK.2's series)."""
    s, j = t / 30, 1
    while True:
        x = t / 5.0 ** j
        y = psi_f(x)
        s += 5.0 ** j * 2 * y / ((y + 3) * (y + 5)) * K_f(x)
        if x < 1e-16:
            break
        j += 1
    y1 = psi_f(t / 5)
    return s + 5 * y1 / (5 + y1) * K_f(t / 5)


def B1_f(n, t):
    M = max(1.0, t) ** GAM
    return t * KAP / 20 * (CS * n + (1 + CS) * M) + 1.001 * t / 30


def A4_f(n, t):
    M = max(1.0, t) ** GAM
    v = t / 5.0 ** n
    db = v * (0.1 + KAP * (n + M) / 80)
    return (CS * t * KAP / 20 * (n + M) * db + CS / 2 * 5.0 ** -n * (t * KAP / 20) ** 2 * (n + M * M / 3)
            + t * KAP / 20 * M * db + 5.0 ** (2 - n) * (t * KAP / 100) ** 2 * M * M / 8 + CT * t * t * 5.0 ** -n)


def delta5n_f(n, t):
    import gasket_fractional_corner_h_alpha_sharp_rate as fb
    return 5.0 ** n * fb.split_float(n, t)[1]


def float_fk2_check():
    ok, w = True, 0.0
    for n in (5, 6):
        for k in range(-3, 40):
            t = 5.0 ** (k / 3)
            if t > 5.0 ** n / 100:
                break
            d5, Q = delta5n_f(n, t), Q_f(t)
            ok &= d5 <= B1_f(n, t)
            w = max(w, abs(d5 - Q) / A4_f(n, t))
    return ok, w


def mp_lemma_check():
    import gasket_fractional_corner_h_alpha_second_order as fi
    mp, psi, P_inf, Pn_z = fi.mp_setup(60)

    def Pi(u):
        s, i = mp.mpf(1), 1
        while u / mp.mpf(5) ** i > mp.mpf(10) ** -45:
            y = psi(u / mp.mpf(5) ** i)
            s *= 1 + y / (y + 5)
            i += 1
        return s

    ok, worst = True, 0.0
    for m in range(0, 9):
        for k in range(-24, 14):
            u = mp.mpf(5) ** (mp.mpf(k) / 3)
            w = u / mp.mpf(5) ** m
            if w > mp.mpf(1) / 100:
                continue
            y = w
            for _ in range(m):
                y = y * (y + 5)
            H = mp.mpf(5) ** m * (mp.log(psi(u)) - mp.log(y))
            K = u / 20 * Pi(u)
            d = w / 10 + w * mp.mpf(KAP) / 80 * (m + max(mp.mpf(1), u) ** mp.mpf(GAM))
            ok &= (K - H >= 0) and (K - H <= K * d) and (K <= u * mp.mpf(KAP) / 20 * max(mp.mpf(1), u) ** mp.mpf(GAM))
            worst = max(worst, float((K - H) / (K * d)))
    return ok, worst


def mp_fk2_check():
    import gasket_fractional_corner_h_alpha_second_order as fi
    mp, psi, P_inf, Pn_z = fi.mp_setup(60)

    def logf(s):
        return -mp.log(6 * P_inf(s) * (5 + psi(s / 5)))

    ok, w = True, 0.0
    for n in (6, 8, 12):
        tmax = min(3.0 ** n, 5.0 ** n / 100)
        for k in range(-6, 40, 2):
            t = 5.0 ** (k / 3)
            if t > tmax:
                break
            tt = mp.mpf(t)
            Q = -(tt * tt / 20) * mp.diff(logf, tt) + tt / 30
            P, y1 = P_inf(tt), psi(tt / 5)
            Pn, z = Pn_z(n, tt)
            d5 = mp.mpf(5) ** n * (mp.log(P / Pn) + mp.log((5 + y1) / (5 + z)))
            ok &= float(d5) <= B1_f(n, t)
            w = max(w, float(abs(d5 - Q)) / A4_f(n, t))
    return ok, w


# ---------------- arb: pointwise-bound polynomials in (t, M) ----------------
def arb_consts():
    from flint import arb as A
    kap = (A(1) / 10).exp().__truediv__(4).exp()
    cs = 4 - A(15).sqrt()
    gam = A(2).log() / A(5).log()
    ct = A(356) / 10000 / 24 + A(2) / 15 * A(10003) / 10000 / 80
    return A, kap, cs, gam, ct


def lam_bar(n):
    A, kap, cs, gam, ct = arb_consts()
    T = A(3) ** n
    b0 = kap / 20 * cs * n + A(1001) / 30000
    b1 = kap / 20 * (1 + cs)
    return (T * (b0 + b1 * T ** gam) / A(5) ** n).upper()


def float_consts():
    return float, KAP, CS, GAM, CT


def lam_bar_float(n):
    T = 3.0 ** n
    return T * (KAP / 20 * CS * n + 1001 / 30000 + KAP / 20 * (1 + CS) * T ** GAM) / 5.0 ** n


def polys(n, Lam, consts=None):
    """Return (P3, P4): dicts {(k, j): coeff}, term = coeff t^k M^j; P3 bounds |X_n - X|, P4 bounds |X_n - X + (5/9)^n (tR/2)^2| on t <= 3^n.
    consts = None: arb (certificate); consts = float_consts(): the same formulas in floats (CI mirror)."""
    A, kap, cs, gam, ct = arb_consts() if consts is None else consts
    b0 = kap / 20 * cs * n + A(1001) / 30000
    b1 = kap / 20 * (1 + cs)
    d0 = A(1) / 10 + kap * n / 80
    d1 = kap / 80
    f5, f3, r = A(5) ** (-n), A(3) ** (-n), (A(3) / 5) ** n
    eL = math.exp(Lam) if A is float else A(Lam).exp()
    q59 = (A(5) / 9) ** n
    common = {}

    def add(P, k, j, c):
        P[(k, j)] = P.get((k, j), A(0)) + c

    # A1
    add(common, 2, 0, f3 * eL / 6 * b0); add(common, 2, 1, f3 * eL / 6 * b1)
    # A3
    add(common, 2, 0, f5 * eL / 2 * b0 * b0); add(common, 2, 1, f5 * eL * b0 * b1); add(common, 2, 2, f5 * eL / 2 * b1 * b1)
    add(common, 2, 0, f3 * (1 + r) / 6 * b0); add(common, 2, 1, f3 * (1 + r) / 6 * b1)
    # A4
    c = cs * kap / 20 * f5
    add(common, 2, 0, c * n * d0); add(common, 2, 1, c * (d0 + n * d1)); add(common, 2, 2, c * d1)
    c = cs / 2 * f5 * (kap / 20) ** 2
    add(common, 2, 0, c * n); add(common, 2, 2, c / 3)
    c = kap / 20 * f5
    add(common, 2, 1, c * d0); add(common, 2, 2, c * d1)
    add(common, 2, 2, A(5) ** (2 - n) * (kap / 100) ** 2 / 8)
    add(common, 2, 0, ct * f5)
    P3 = dict(common)
    add(P3, 2, 0, q59 * (1 + r) ** 2 / 36)
    P4 = dict(common)
    add(P4, 3, 0, q59 * (2 + r) / 36 * f5 * eL * b0); add(P4, 3, 1, q59 * (2 + r) / 36 * f5 * eL * b1)
    add(P4, 2, 0, q59 * (2 + r) / 36 * r)
    add(P4, 3, 0, q59 * (1 + r) ** 3 * f3 / 216)
    return P3, P4


def integrate_poly(P, Wf, a0):
    """sum coeff * int t^(k - a) M^j f <= coeff * [W(a0-k) (+ W(a0-k-q_j))]/2, q_1 = 1/2, q_2 = 1."""
    s = 0
    for (k, j), c in P.items():
        if j == 0:
            m = Wf(a0 - k) / 2
        else:
            m = (Wf(a0 - k) + Wf(a0 - k - Fr(j, 2))) / 2
        s += c * m
    return s


def tail(n, alo=ALO, J=None):
    """FK.3 tail beyond T = 3^n, all Re alpha >= alo (t^-a <= t^(-alo) <= t^3 on t >= 1): (S_n/6) T^(p+1) y_T^(-N)/(N-p-1), p = 2 - alo."""
    A, kap, cs, gam, ct = arb_consts()
    p = 2 - alo
    S = A(5) ** n + (A(5) / 3) ** n / 6 + A(2) / 15 + A(1) / 30 + kap / 20 * ((1 + cs) + (A(1) / 10).exp() / 6) + (A(5) / 9) ** n / 36
    T = A(3) ** n
    best = None
    Js = [J] if J is not None else range(3, n)
    for JJ in Js:
        y = T / A(5) ** n
        for _ in range(n - 1 - JJ):
            y = y * (y + 5)
        N = 2 ** JJ
        if N <= p + 1 or not bool(y > 1):
            continue
        val = S / 6 * T ** (int(p) + 1) / y ** N / (N - int(p) - 1)
        if best is None or bool(val < best):
            best = val
    return best.upper()


def tail_analytic_ok(nfrom=41):
    """n >= nfrom: log(3^n tail_n) <= n(ln5 + 7 ln3) - 2^((n-2)/3) sigma(n), sigma(n) = n(ln3 - ln5/3) - ln5 (J = floor(n/3), y_T >= T/5^(J+1),
    S_n/6 <= 5^n/3); g(n) = 2^((n-2)/3) sigma(n) - n(ln5 + 7 ln3) >= 1000 at nfrom and g(n+1) - g(n) > 0 there (and the increment increases)."""
    from flint import arb as A
    l3, l5 = A(3).log(), A(5).log()

    def g(n):
        return A(2) ** (A(n - 2) / 3) * (n * (l3 - l5 / 3) - l5) - n * (l5 + 7 * l3)

    inc = A(2) ** (A(nfrom - 2) / 3) * ((A(2) ** (A(1) / 3) - 1) * (nfrom * (l3 - l5 / 3) - l5) + A(2) ** (A(1) / 3) * (l3 - l5 / 3)) - (l5 + 7 * l3)
    return bool(g(nfrom) > 1000) and bool(inc > 0) and bool(nfrom * (l3 - l5 / 3) - l5 > 0)


def V3_cert(acb, arb, RY, psi, a: Fr, low=24, tol=40):
    """Enclosure of V3(a) = -(1/8) int t^(2-a) R^3/(5+psi(t/5)) dt (real a < 1)."""
    eps = arb(5) ** (-low)
    edges = [arb(5) ** m for m in range(-low, 9)]
    al = arb(a.numerator) / a.denominator

    def f(z, analytic):
        R, y1 = RY(z)
        return R * R * R / (8 * (5 + y1)) * ((2 - al) * z.log()).exp()

    tot = arb(0)
    for lo_, hi_ in zip(edges, edges[1:]):
        tot += acb.integral(f, lo_, hi_, rel_tol=arb(2) ** -tol, abs_tol=arb(2) ** -(tol + 10)).real
    small = eps ** (3 - al) / (3 - al) / 1080          # R <= 1/3, 5 + psi >= 5
    R8 = RY(5 ** 8)[0].real.upper()
    p7 = psi(5 ** 7).real.lower()
    b = a - 2
    neg = max(Fr(0), -b)
    negb = arb(neg.numerator) / neg.denominator
    assert bool(arb(5) ** (1 + negb) / p7 <= arb(1) / 2)
    T8 = R8 * 4 * arb(5) ** 8 * arb(5) ** (negb * 9) / p7       # W_cert's tail at b = a - 2, times R^2/8 <= 1/72
    up = tot.upper() + small.upper() + (2 * T8 / 72).upper()
    return -up, -tot.lower()


# ---------------- mpmath (OBSERVED) ----------------
def mp_pointwise(ts, ns):
    import gasket_fractional_corner_h_alpha_second_order as fi
    mp, psi, P_inf, Pn_z = fi.mp_setup(80)
    out = []
    for t in ts:
        t = mp.mpf(t)

        def logf(s):
            return -mp.log(6 * P_inf(s) * (5 + psi(s / 5)))

        P = P_inf(t)
        R = 1 / (3 * P)
        f = R / (2 * (5 + psi(t / 5)))
        X = 2 * t / 15 + t * t / 20 * mp.diff(logf, t)
        row = []
        for n in ns:
            Pn, z = Pn_z(n, t)
            fn = 1 / ((3 * Pn + t / 2 * mp.mpf(3) ** -n * (1 + (mp.mpf(3) / 5) ** n * Pn)) * 2 * (5 + z))
            Xn = (mp.mpf(5) / 3) ** n * (mp.mpf(3) ** n * (1 - fn / f) - t * R / 2)
            row.append((n, Xn - X))
        out.append((t, R, row))
    return mp, out


def mp_observed(alphas, ns, N=400):
    import gasket_fractional_corner_h_alpha_second_order as fi
    mp, psi, P_inf, Pn_z = fi.mp_setup(70)
    x0, x1 = mp.log(mp.mpf(10) ** -20), mp.log(mp.mpf(5) ** 9)
    h = (x1 - x0) / N
    acc = {(a, n): 0 for a in alphas for n in ns}
    Vacc, Wacc, V3acc = ({a: 0 for a in alphas} for _ in range(3))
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
            V3acc[a] += wgt * t ** (2 - a) * f * R * R / 4
    res = []
    for a in alphas:
        V, Wm1, V3 = Vacc[a] * h / 3, Wacc[a] * h / 3, -V3acc[a] * h / 3
        V2 = (2 + 3 * a) * Wm1 / 120
        rows = [(n, ((acc[(a, n)] * h / 3 - V) * (mp.mpf(5) / 3) ** n - V2) * (mp.mpf(9) / 5) ** n) for n in ns]
        res.append((a, V2, V3, rows))
    return mp, res


def main() -> int:
    t0 = time.time()
    print("Theorem FK: explicit remainder (5/9)^n for FI's second-order term and the third-order term V3 = -(1/4) int t^(2-a) f R^2."
          " Functions on a graph, not a flux, not thrust.", flush=True)
    fails = []

    def check(ok, msg):
        print(("  ok   " if ok else "  FAIL ") + msg, flush=True)
        if not ok:
            fails.append(msg)

    # ---- FK.1 ----
    check(psi_coeff_ok(), "FK.1: EV.1 coefficients a_2 = 1/20, a_3 = 1/1200, 0 <= a_k <= 20^(1-k) (k <= 40, exact)")
    check(lemma_S_ok(), "FK.1 (S): 1 - w/10 <= r_0(w) <= 1 on (0, 1/100] (exact rational polynomial inequalities)")
    # mpmath sanity of FK.1's ratio lemma and FK.2's pointwise bound (OBSERVED numerics of proved inequalities; floats cancel here)
    okR, worst = mp_lemma_check()
    check(okR, f"FK.1 mpmath sanity: 0 <= K - H_m <= K delta_m and K <= (u kap/20) M (m <= 8, w <= 1/100; max (K-H)/(K delta) = {worst:.3f})")
    ok2, w2 = mp_fk2_check()
    check(ok2 and w2 < 1, f"FK.2 mpmath sanity (n = 6, 8, 12, t <= min(3^n, 5^n/100)): 5^n Delta <= B1 and max |5^n Delta - Q|/A4 = {w2:.3f} < 1")
    ok2f, w2f = float_fk2_check()
    check(ok2f and w2f < 1, f"FK.2 float sanity (n = 5, 6, t in [0.1, 5^n/100]): max |5^n Delta - Q|/A4 = {w2f:.3f} < 1")

    # ---- arb ----
    import gasket_fractional_corner_h_alpha_sharp_rate as fb
    ev, acb, arb, RY, psi = fb.arb_setup()
    A, kap, cs, gam, ct = arb_consts()
    check(bool(gam < A(1) / 2) and bool(cs < A("0.12702")) and bool(kap < A("1.3183")), "constants: gam = log5(2) < 1/2, c* < 0.12702, kap < 1.3183")
    check(bool((A(3) / 5) ** 10 <= A(1) / 100), "v = t/5^n <= (3/5)^n <= 1/100 on t <= 3^n for n >= 10 (FK.1 applies with w = v)")
    q = A(3) ** (1 + gam) / 5
    lams = [lam_bar(n) for n in range(N0, 61)]
    check(bool(q < 1) and all(bool(lams[i + 1] <= lams[i]) for i in range(len(lams) - 1)) and bool(A(3) / 5 * A(N0 + 1) / N0 < 1),
          f"Lam_n = 5^-n B1(3^n) = (3/5)^n (c n + d) + b1 q^n decreasing for n >= 12 (q < 1, (3/5)(13/12) < 1); Lam_12 <= {A(lams[0]).str(6, radius=False)}")
    check(bool(A(9) / 25 * (A(N0 + 1) / N0) ** 2 < 1), "rho^n n^k (rho <= 3/5, k <= 2) decreasing for n >= 12: (3/5)(13/12)^2 < 1")

    Wcache = {}

    def Wf(b):
        if b not in Wcache:
            Wcache[b] = fb.W_cert(acb, arb, RY, psi, b)
        return Wcache[b][1]

    def Wlo(b):
        Wf(b)
        return Wcache[b][0]

    # tails
    tails = {n: tail(n) for n in range(N0, 41)}
    t3 = max(A(tails[n]) * (A(9) / 5) ** n for n in tails)
    t4 = max(A(tails[n]) * A(3) ** n / n for n in tails)
    check(bool(t3 < A(10) ** -20) and bool(t4 < A(10) ** -20) and tail_analytic_ok(41),
          f"FK.3 tail: (9/5)^n tail_n <= {t3.upper().str(3, radius=False)}, 3^n tail_n / n <= {t4.upper().str(3, radius=False)} for 12 <= n <= 40 (arb, best J), and < e^-1000 for n >= 41 (analytic)")
    print(f"   tail_12 <= {A(tails[12]).str(4, radius=False)}  ({time.time() - t0:.0f}s)", flush=True)

    # constants per cell
    P3_12, P4_12 = polys(N0, lams[0])
    C3, C4 = {}, {}
    for a0, a1 in CELLS:
        c3 = (A(9) / 5) ** N0 * integrate_poly(P3_12, Wf, a0) + t3
        c4 = A(3) ** N0 * integrate_poly(P4_12, Wf, a0) / N0 + t4
        C3[(a0, a1)], C4[(a0, a1)] = c3.upper(), c4.upper()
    # monotonicity sanity n = 12..40 at two cells
    for a0 in (Fr(-3), Fr(0)):
        seq3 = [(A(9) / 5) ** n * integrate_poly(polys(n, lam_bar(n))[0], Wf, a0) for n in range(N0, 41)]
        seq4 = [A(3) ** n * integrate_poly(polys(n, lam_bar(n))[1], Wf, a0) / n for n in range(N0, 41)]
        check(all(bool(x.upper() <= seq3[0].upper()) for x in seq3) and all(bool(x.upper() <= seq4[0].upper()) for x in seq4),
              f"normalised bounds at a0 = {a0}: n = 13..40 never exceed the n = 12 value (consistent with the monotone-structure argument)")
    print(f"   W values certified: {len(Wcache)}  ({time.time() - t0:.0f}s)", flush=True)
    print("   " + ", ".join(f"W({b}) in [{lo.str(13, radius=False)}, {hi.str(13, radius=False)}]" for b, (lo, hi) in sorted(Wcache.items())), flush=True)
    for (a0, a1) in CELLS:
        print(f"   FK.3/FK.4 cell [{a0}, {a1}]: C3 <= {A(C3[(a0, a1)]).str(6, radius=False)},  C4 <= {A(C4[(a0, a1)]).str(6, radius=False)}"
              f"   (W(a0-2)/72 = {(Wf(a0 - 2) / 72).str(6, radius=False)})", flush=True)
        check(bool(A(C3[(a0, a1)]) < A(Wf(a0 - 2)) / 72 * A("1.1")), f"C3[{a0},{a1}] within 10% of the leading A2 piece W(a0-2)/72")

    # ---- FK.5(a) sign ----
    first = {}
    for (a0, a1) in CELLS:
        if a0 < Fr(-2, 3) < a1:
            continue
        dist = min(abs(2 + 3 * a0), abs(2 + 3 * a1))
        Wm = Wlo(a1 - 1)
        n = N0
        while not bool(A(dist.numerator) / dist.denominator * Wm / 120 > A(C3[(a0, a1)]) * (A(5) / 9) ** n):
            n += 1
        first[(a0, a1)] = n
    print("   FK.5(a) first n (>= 12) with sign(3^n D_n - V) = sign(2+3a) on the whole cell: "
          + ", ".join(f"[{a0},{a1}]: {n}" for (a0, a1), n in first.items()), flush=True)
    cm = (Fr(-3, 4), Fr(-1, 2))
    eta = [(n, (40 * A(C3[cm]) * (A(5) / 9) ** n / Wlo(Fr(-3, 2))).upper()) for n in (12, 20, 30, 40)]
    print("   FK.5(a) cell [-3/4,-1/2]: sign = sign(2+3a) when |a + 2/3| > eta_n: " + ", ".join(f"eta_{n} <= {A(e).str(3, radius=False)}" for n, e in eta), flush=True)
    check(all(n <= 40 for n in first.values()), "FK.5(a): every cell away from -2/3 has an explicit first n <= 40")

    # ---- V3 enclosures and FK.5(b) ----
    V3v = {}
    for a in (Fr(-2, 3), Fr(0), Fr(-1)):
        V3v[a] = V3_cert(acb, arb, RY, psi, a)
        print(f"   V3({a}) in [{V3v[a][0].str(14, radius=False)}, {V3v[a][1].str(14, radius=False)}]  ({time.time() - t0:.0f}s)", flush=True)
    check(all(bool(V3v[a][1] < 0) for a in V3v), "V3 < 0 certified at alpha = -2/3, 0, -1")
    absV3 = -V3v[Fr(-2, 3)][1]
    n = N0
    while not bool(absV3 > A(C4[cm]) * n * (A(3) / 5) ** n):
        n += 1
    nstar = n
    # beyond nstar: n (3/5)^n decreasing, so it holds for all larger n
    check(nstar <= 60, f"FK.5(b): at alpha = -2/3, |V3| > C4 n (3/5)^n for every n >= n_* = {nstar}, so 3^n D_n(-2/3) < V(-2/3) for all n >= {nstar}")

    # ---- FK.5(c) monotonicity on [-3,-1] ----
    mins = []
    for (a0, a1) in CELLS:
        if a1 > -1:
            continue
        Vlo = A(fb.V_piece_lower(acb, arb, RY, a0, -24, 0)) + A(fb.V_piece_lower(acb, arb, RY, a1, 0, 5))
        V2up = A(abs(2 + 3 * a0).numerator) / abs(2 + 3 * a0).denominator * Wf(a0 - 1) / 120
        m = 2 * Vlo / 3 - A(4) / 5 * (A(3) / 5) ** N0 * V2up - A(10) / 9 * A(3) ** (-N0) * A(C3[(a0, a1)])
        mins.append(m.lower())
        print(f"   FK.5(c) [{a0}, {a1}]: V >= {Vlo.str(8, radius=False)}, |V2| <= {V2up.str(8, radius=False)}, margin 3^n(G_(n+1)-G_n) >= {m.lower().str(6, radius=False)}  ({time.time() - t0:.0f}s)", flush=True)
        check(bool(m > 0), f"FK.5(c): G_(n+1) > G_n for every n >= 12 and real alpha in [{a0}, {a1}]")

    # ---- FK.6 OBSERVED ----
    full = os.environ.get("FK_FULL") == "1"
    ns = [12, 16, 20] if not full else [12, 16, 20, 30]
    mp, pw = mp_pointwise([0.5, 5, 50, 500], ns)
    okp = True
    for t, R, row in pw:
        tf = float(t)
        s = f"   t = {tf:g}: -(tR/2)^2 = {mp.nstr(-(t * R / 2) ** 2, 8)};"
        for n, d in row:
            M = max(1.0, tf) ** GAM
            P3, _ = polys(n, lam_bar(n))
            bnd = sum(float(c.upper().mid()) * tf ** k * M ** j for (k, j), c in P3.items())
            okp &= abs(float(d)) <= bnd
            s += f"  n={n}: (9/5)^n (X_n - X) = {mp.nstr(d * (mp.mpf(9) / 5) ** n, 8)} (|X_n - X|/bound = {abs(float(d)) / bnd:.3f})"
        print(s, flush=True)
    check(okp, "FK.6 OBSERVED: mpmath |X_n - X| below the FK.2/FK.3 pointwise bound at t = 0.5, 5, 50, 500")
    alphas = ["0", "-0.6666666666666666666666666666666666666666667"]
    nso = [12, 20, 30] if not full else [12, 20, 30, 40]
    mp, res = mp_observed([mp.mpmathify(x) for x in alphas], nso, N=400 if not full else 800)
    for a, V2, V3, rows in res:
        print(f"   alpha = {mp.nstr(a, 6)}: V2 ~ {mp.nstr(V2, 10)}, V3 (same grid) ~ {mp.nstr(V3, 12)}", flush=True)
        for n, x in rows:
            print(f"      n = {n}: (9/5)^n [(5/3)^n (3^n D_n - V) - V2] ~ {mp.nstr(x, 12)}   minus V3 ~ {mp.nstr(x - V3, 4)}", flush=True)
        check(abs(rows[-1][1] - V3) <= 1e-3 * abs(V3), f"FK.6 OBSERVED alpha = {mp.nstr(a, 6)}: third-order coefficient within 1e-3 of V3")
    print(f"elapsed {time.time() - t0:.1f}s", flush=True)
    if fails:
        print(f"{len(fails)} FAILED")
        return 1
    print("all FK checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
