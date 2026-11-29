#!/usr/bin/env python3
"""Theorem FP: the zero beta_4 of Delta_4 = G_5 - G_4 in (-7/2, -13/4) is UNIQUE and simple (FO's kept limit 'uniqueness of beta_4').

FP.1 (THEOREM, arb 256 bit + FN.2 tails).  Delta_4'(a) = int_0^oo (-ln t) t^-a (f_5 - f_4) dt (FE.3 differentiation under the integral, G_n holomorphic on Re a > -2^(n-1)).
  On each alpha-cell [a0,a1] the integrand is evaluated with alpha an arb BALL; head t<=5^-30 bounded by |f5-f4|_ball * int_0^eps (-ln t) t^-a dt,
  blocks [5^m,5^(m+1)], m=-30..M-1 by acb.integral, tail t>=5^M by C_n int ln t t^(-a-k_n) (FN.2) = C T^(1-p)(ln T/(p-1)+1/(p-1)^2), p = a0 + k_n (worst alpha = a0).
  If the lower endpoint of the enclosure is > 0 on every cell covering [-7/2,-13/4], Delta_4 is strictly increasing there, so (with FO.2's signs) beta_4 is the unique zero in [-7/2,-13/4], simple.
Functions on a graph, not a flux. Nothing here is thrust. No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations
import sys
import time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_below_minus3_crossing as fo  # noqa: E402

CELLS = int(sys.argv[1]) if len(sys.argv) > 1 else 16


def dcell(a0, a1, n=4, M=60, tol=30):
    from flint import acb, arb, ctx
    ctx.prec = fo.PREC
    A0, A1 = fo._q(a0), fo._q(a1)
    A = arb((A0 + A1) / 2, (A1 - A0) / 2)
    f1, k1, c1 = fo.make(n)
    f2, k2, c2 = fo.make(n + 1)
    assert 5 ** M >= max(c1["T"], c2["T"])
    eps = arb(5) ** fo.EPS_EXP
    ball = acb(arb(eps / 2, eps / 2))
    fb = abs((f2(ball) - f1(ball)).real)
    head = fb * eps ** (1 - A) * (-(eps.log()) / (1 - A) + 1 / (1 - A) ** 2)
    def F(z, an):
        return -z.log() * (f2(z) - f1(z)) * (-A * z.log()).exp()
    tot = arb(0)
    for m in range(fo.EPS_EXP, M):
        tot += acb.integral(F, arb(5) ** m, arb(5) ** (m + 1), rel_tol=arb(2) ** -tol, abs_tol=arb(2) ** -(tol + 20)).real
    T = arb(5) ** M
    tail = arb(0)
    for c in (c1, c2):
        C = arb(c["C"].numerator) / c["C"].denominator
        p = A0 + c["k"]
        tail += C * T ** (1 - p) * (T.log() / (p - 1) + 1 / (p - 1) ** 2)
    return tot + arb(0, (head.upper() + tail.upper()))


def adapt(a0, a1, depth=0, maxd=4):
    """certified: returns list of (a0,a1,lower endpoint as float) cells with Delta_4' > 0 (lower bound), or raises."""
    d = dcell(a0, a1)
    lw = d.lower()
    if lw > 0:
        return [(a0, a1, float(lw.mid()))]
    if depth >= maxd:
        raise RuntimeError(f"not certified on [{a0},{a1}]: {d}")
    m = (a0 + a1) / 2
    return adapt(a0, m, depth + 1, maxd) + adapt(m, a1, depth + 1, maxd)


def job(i):
    lo, hi = Fr(-7, 2), Fr(-13, 4)
    a0 = lo + (hi - lo) * i / CELLS
    a1 = lo + (hi - lo) * (i + 1) / CELLS
    try:
        return adapt(a0, a1)
    except RuntimeError as e:
        return str(e)


def main():
    from multiprocessing import Pool
    t0 = time.time()
    ok = True
    with Pool(4) as pool:
        res = pool.map(job, range(CELLS), chunksize=1)
    minlow = None
    ncell = 0
    for r in res:
        if isinstance(r, str):
            ok = False
            print("FAIL", r)
            continue
        for a0, a1, lw in r:
            ncell += 1
            minlow = lw if minlow is None else min(minlow, lw)
            print(f"[{a0},{a1}]: Delta_4' >= {lw:.6g}")
    print(f"cells {ncell}; min certified lower bound {minlow}")
    print(f"runtime {time.time() - t0:.1f} s")
    print("FP certified" if ok else "FP FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
