#!/usr/bin/env python3
"""Theorem FM: the divergence side of EX.1's convergence window, exactly, for n = 1..6 (FL's kept limit "alpha < -3 OPEN"; FL.1 did n = 1, 2 only).

Setting (EX/FL): G_n(alpha) = rho^-n H_n(alpha) = int_0^oo t^-alpha f_n dt with f_n > 0 rational in t (FL's f_rational, exact).
  FM.1 (THEOREM, exact rationals).  For n = 1..6, f_n = N_n/D_n with deg D_n - deg N_n = 2^(n-1) + 1 =: k_n (2, 3, 5, 9, 17, 33 for n = 1..6),
        N_n's and D_n's leading coefficients positive, and with c_n = (lead N_n / lead D_n)/2 and T_n (printed) the polynomial t^(k_n) N_n - c_n D_n shifted to t = T_n + u
        has all coefficients >= 0 and D_n(T_n + u) has all coefficients > 0 (so D_n > 0, t^(k_n) N_n >= c_n D_n there).  Hence f_n(t) >= c_n t^-k_n for t >= T_n.
  FM.2 (THEOREM, from FM.1).  H_n(alpha) = +oo for every real alpha <= -2^(n-1), n = 1..6: t^-alpha f_n >= c_n t^(-alpha-k_n) >= c_n / t for t >= max(T_n, 1)
        when -alpha >= k_n - 1 = 2^(n-1).  (n = 1, 2 reproduce FL.1.)  Together with EX.1 (ASSUMPTION: convergence for alpha > -2^(n-1); the exact
        threshold is therefore a theorem for n <= 6 on the divergence side) G_n is finite exactly on (-2^(n-1), 1) for n <= 6 given EX.1's other half.
  FM.3 (THEOREM consequence; KEPT FAILURE, degenerate).  For n = 3: G_3 = +oo on alpha <= -4, while G_4 < oo on (-8, 1) by EX.1 (ASSUMPTION, finiteness half), so G_4 < G_3 on (-8, -4] and
        the n = 3 step is undefined on alpha <= -8 (G_4 = +oo for alpha <= -8 by FM.2); in general the step n -> n+1 is degenerate (G_(n+1) < G_n = +oo)
        on (-2^n, -2^(n-1)] for n <= 5.  So FL's statement 'G_n is increasing for n >= k(alpha)' needs k(alpha) >= 4 on [-4,-3] and k >= 5 on (-8,-4], etc.; the start index
        is at least n_0(alpha) = min{n : alpha > -2^(n-1)} (sharp lower bound for k).  Whether G_(k) > G_(k-1) beyond that point holds below -3 is OPEN.
Functions on a graph, not a flux.  Nothing here is thrust.  No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations

import sys
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_corner_h_alpha_monotone_negative as fl  # noqa: E402

N_MAX = 6


def _trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def certify(n):
    num, den = (_trim(x) for x in fl.f_rational(n))
    k = len(den) - len(num)
    c = (num[-1] / den[-1]) / 2
    tk = [Fr(0)] * k + [Fr(1)]
    diff = fl._padd(fl._pmul(tk, num), fl._pscale(den, -c))   # t^k N - c D
    T = 1
    while True:
        sd, sn = _trim(fl._pshift(diff, T)), _trim(fl._pshift(den, T))
        if all(x >= 0 for x in sd) and all(x > 0 for x in sn):
            break
        T *= 2
        if T > 10 ** 9:
            raise RuntimeError("no T found")
    return {"n": n, "degN": len(num) - 1, "degD": len(den) - 1, "k": k, "k_expected": 2 ** (n - 1) + 1,
            "lead_pos": num[-1] > 0 and den[-1] > 0, "c": c, "T": T}


def float_check(n, t=1e6):
    """float sanity: t^k f_n(t) -> 2c (non-rigorous)."""
    num, den = fl.f_rational(n)
    num, den = _trim(num), _trim(den)
    k = len(den) - len(num)
    return (float(fl._peval(num, Fr(t)) / fl._peval(den, Fr(t))) * t ** k, float(num[-1] / den[-1]) if n <= 4 else None)


def main():
    ok = True
    for n in range(1, N_MAX + 1):
        r = certify(n)
        good = r["k"] == r["k_expected"] and r["lead_pos"]
        ok &= good
        print(f"n={n}: deg N={r['degN']}, deg D={r['degD']}, k_n={r['k']} (expected 2^(n-1)+1 = {r['k_expected']}), "
              f"c_n={float(r['c']):.6g}, T_n={r['T']} -> H_n = +oo for alpha <= -{2 ** (n - 1)}  [{'OK' if good else 'FAIL'}]")
    for n in (1, 2, 3):
        print("float t^k f_n at t=1e6 vs leading coefficient:", float_check(n))
    print("FM certified" if ok else "FM FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
