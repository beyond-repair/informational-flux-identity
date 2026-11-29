#!/usr/bin/env python3
"""Theorem FN: the finiteness half of EX.1's window, for n = 1..6 (FM's kept limit 'EX.1 finiteness half still an ASSUMPTION').

Setting: G_n(alpha) = int_0^oo t^-alpha f_n dt, f_n = N_n/D_n exact rational (FL's f_rational).
  FN.1 (THEOREM, exact rationals, Sturm).  For n = 1..6, D_n has NO real root in [0, oo): D_n(0) > 0 and the Sturm sequence of D_n has equal sign
        variations at 0 and +oo.  So f_n is continuous (bounded) on [0, oo).
  FN.2 (THEOREM, exact rationals).  With C_n = 2 |lead N_n / lead D_n| and T_n from FM, C_n D_n(T_n+u) -/+ t^k N_n(T_n+u) have all coefficients >= 0,
        so |f_n(t)| <= C_n t^-k_n for t >= T_n, k_n = 2^(n-1)+1.
  FN.3 (THEOREM, from FN.1, FN.2, FM.2).  For real alpha (indeed Re alpha), int_0^oo t^-alpha |f_n| dt < oo iff -2^(n-1) < Re alpha < 1 (n <= 6):
        near 0, t^-alpha integrable iff alpha < 1; near oo, t^(-alpha-k_n) integrable iff alpha > -2^(n-1) (divergence half = FM.2, for f_n >= 0 tail).
        So EX.1's finiteness half is a THEOREM for n <= 6 (Lebesgue integral of the explicit rational function), and G_n is finite exactly on (-2^(n-1), 1).
Functions on a graph, not a flux.  Nothing here is thrust.  No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations
import sys
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_corner_h_alpha_monotone_negative as fl  # noqa: E402
import gasket_fractional_divergence_threshold as fm  # noqa: E402

N_MAX = 6
_trim = fm._trim


def pdivmod_rem(a, b):
    a = list(a)
    while len(a) >= len(b) and a:
        q = a[-1] / b[-1]
        s = len(a) - len(b)
        for i, x in enumerate(b):
            a[s + i] -= q * x
        a.pop()
        a = _trim(a)
    return a


def sturm(p):
    dp = [i * c for i, c in enumerate(p)][1:]
    seq = [list(p), dp]
    while True:
        r = pdivmod_rem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-x for x in r])
    return seq


def var(signs):
    s = [x for x in signs if x != 0]
    return sum(1 for a, b in zip(s, s[1:]) if a * b < 0)


def sgn(x):
    return (x > 0) - (x < 0)


def no_root_nonneg(p):
    """returns (D(0)>0, roots in (0,oo) counted by Sturm [0,oo) incl. distinct-root convention), gcd degree"""
    seq = sturm(p)
    at0 = [sgn(q[0]) for q in seq]
    atinf = [sgn(q[-1]) for q in seq]
    return p[0] > 0, var(at0) - var(atinf), len(seq[-1]) - 1


def certify(n):
    num, den = (_trim(x) for x in fl.f_rational(n))
    k = len(den) - len(num)
    pos0, nroots, gcdeg = no_root_nonneg(den)
    r = fm.certify(n)
    C = 2 * abs(num[-1] / den[-1])
    tk = [Fr(0)] * k + [Fr(1)]
    tn = fl._pmul(tk, num)
    up = fl._padd(fl._pscale(den, C), fl._pscale(tn, -1))   # C D - t^k N
    lo = fl._padd(fl._pscale(den, C), tn)                   # C D + t^k N
    T = r["T"]
    ok_tail = all(x >= 0 for x in _trim(fl._pshift(up, T))) and all(x >= 0 for x in _trim(fl._pshift(lo, T)))
    return {"n": n, "k": k, "D0pos": pos0, "nroots": nroots, "gcd_deg": gcdeg, "T": T, "tail": ok_tail, "C": C}


def main():
    ok = True
    for n in range(1, N_MAX + 1):
        r = certify(n)
        good = r["D0pos"] and r["nroots"] == 0 and r["tail"] and r["k"] == 2 ** (n - 1) + 1
        ok &= good
        print(f"n={n}: D(0)>0 {r['D0pos']}, Sturm roots in (0,oo) = {r['nroots']} (gcd(D,D') deg {r['gcd_deg']}), |f|<=C t^-{r['k']} for t>={r['T']} "
              f"(C={float(r['C']):.6g}) {r['tail']} -> G_n finite on (-{2 ** (n - 1)}, 1)  [{'OK' if good else 'FAIL'}]")
    # sanity (negative control): Sturm detects a known root
    ctrl = [Fr(2), Fr(-1), Fr(-2), Fr(1)]
    sq = sturm(ctrl)
    print("control (t-1)(t-2)(t+1) roots in (0,oo):", var([sgn(q[0]) for q in sq]) - var([sgn(q[-1]) for q in sq]), "(expected 2)")
    print("FN certified" if ok else "FN FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
