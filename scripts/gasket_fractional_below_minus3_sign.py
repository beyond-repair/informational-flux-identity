#!/usr/bin/env python3
"""Theorem FQ: sign of Delta_4 = G_5 - G_4 between FO's witnesses (FP's kept limit 'sign outside the bracket between witnesses').

FQ.1 (THEOREM, arb 256 bit + FN.2 tails).  On each alpha-cell [a0,a1] the VALUE integral int t^-a (f_5-f_4) dt is enclosed with alpha an arb ball
  (FO's evaluator; head by ball bound; blocks [5^m,5^(m+1)], m=-30..59; tail by C_n 5^(M(1-p))/(p-1), p = a0 + k_n the worst alpha in the cell).
  A cell is certified only if the enclosure's lower endpoint > 0 (POS cells) or upper endpoint < 0 (NEG cells); never a midpoint sign.
Functions on a graph, not a flux. Nothing here is thrust. No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations
import sys
import time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_below_minus3_crossing as fo  # noqa: E402

POS = [(Fr(-13, 4), Fr(-3), 16)]          # (lo, hi, initial cells): Delta_4 > 0
NEG = [(Fr(-15, 2), Fr(-7, 2), 8)]        # Delta_4 < 0


def vcell(a0, a1, n=4, M=60, tol=30):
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
    head = fb * eps ** (1 - A) / (1 - A)
    def F(z, an):
        return (f2(z) - f1(z)) * (-A * z.log()).exp()
    tot = arb(0)
    for m in range(fo.EPS_EXP, M):
        tot += acb.integral(F, arb(5) ** m, arb(5) ** (m + 1), rel_tol=arb(2) ** -tol, abs_tol=arb(2) ** -(tol + 30)).real
    T = arb(5) ** M
    tail = arb(0)
    for c in (c1, c2):
        C = arb(c["C"].numerator) / c["C"].denominator
        p = A0 + c["k"]
        tail += C * T ** (1 - p) / (p - 1)
    return tot + arb(0, head.upper() + tail.upper())


def adapt(a0, a1, sign, depth=0, maxd=4):
    d = vcell(a0, a1)
    good = bool(d.lower() > 0) if sign > 0 else bool(d.upper() < 0)
    if good:
        return [(a0, a1, f"{float(d.lower().mid()):.6g}" if sign > 0 else f"{float(d.upper().mid()):.6g}")]
    if depth >= maxd:
        raise RuntimeError(f"not certified on [{a0},{a1}]: {d}")
    m = (a0 + a1) / 2
    return adapt(a0, m, sign, depth + 1, maxd) + adapt(m, a1, sign, depth + 1, maxd)


def job(x):
    lo, hi, N, i, sign = x
    a0 = lo + (hi - lo) * i / N
    a1 = lo + (hi - lo) * (i + 1) / N
    try:
        return sign, adapt(a0, a1, sign)
    except RuntimeError as e:
        return sign, str(e)


def main():
    from multiprocessing import Pool
    t0 = time.time()
    jobs = [(lo, hi, N, i, +1) for lo, hi, N in POS for i in range(N)] + [(lo, hi, N, i, -1) for lo, hi, N in NEG for i in range(N)]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as pool:
        res = pool.map(job, jobs, chunksize=1)
    ok = True
    n = {1: 0, -1: 0}
    for s, r in res:
        if isinstance(r, str):
            ok = False
            print("FAIL", r)
            continue
        for a0, a1, d in r:
            n[s] += 1
            print(f"[{a0},{a1}] {'POS: lower endpoint >' if s > 0 else 'NEG: upper endpoint <'} {d}")
    print(f"certified cells: POS {n[1]}, NEG {n[-1]}")
    print(f"runtime {time.time() - t0:.1f} s")
    print("FQ certified" if ok else "FQ FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
