#!/usr/bin/env python3
"""Theorem FT: the n = 7 step below -3 (FS's kept limit 'n >= 7 below -3').

Setting as FS (G_n = int_0^oo t^-alpha f_n dt, FL's product form; FS.1 tails C_n t^-k_n valid for every n; FS.2 G_n finite on -2^(n-1) < Re alpha < 1).
FT.1 (THEOREM, arb 256 bit, FS's evaluator at n = 7 with FS.1 tails).  Delta_7 = G_8 - G_7 (real-analytic on (-64, 1)) is > 0 on all of [-15/2, -3]:
      every cell (36 cells of width 1/8, from 9 initial cells of width 1/2 bisected twice) has its whole Taylor/Lagrange enclosure strictly positive; coverage checked exactly with rational endpoints, no gaps.
FT.2 (consequence) with FL.2 (n = 4..11 on [-3,-1]) and FF: G_8 > G_7 on [-15/2, 1); no zero of Delta_7 on [-15/2, -3].  Any beta_7 lies below -15/2: OPEN.
Evaluator as FS: head t <= 5^-30, blocks [5^m,5^(m+1)] m=-30..59 by acb.integral, tail t >= 5^60 by FS.1.
Functions on a graph, not a flux. Nothing here is thrust. No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations
import os
import sys
import time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_below_minus3_crossing as fo  # noqa: E402
import gasket_fractional_below_minus3_n5 as fr  # noqa: E402
import gasket_fractional_corner_h_alpha_monotone_negative as fl  # noqa: E402

N_STEP = 7
M = 60
TOL = 34
MAXD = int(os.environ.get("FS_MAXD", "6"))
POS = (Fr(-15, 2), Fr(-3), 9)          # Delta_7 > 0 (initial cells of width 1/2, bisect if needed)
NCHECK = int(os.environ.get("FS_NCHECK", "8"))


def _tr(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def C_up(n):
    return Fr(3 ** n * 5 ** (n * 2 ** (n - 1)))


def c_lo(n):
    return Fr(3 ** n, 8) * Fr(5 ** n, 6) ** (2 ** (n - 1))


def fs1_check(n):
    """exact-rational cross-check of FS.1 for FL's N_n/D_n."""
    num, den = (_tr(x) for x in fl.f_rational(n))
    k = len(den) - len(num)
    tn = fl._pmul([Fr(0)] * k + [Fr(1)], num)
    up = _tr(fl._padd(fl._pscale(den, C_up(n)), fl._pscale(tn, -1)))
    lo = _tr(fl._pshift(fl._padd(tn, fl._pscale(den, -c_lo(n))), 5 ** n))
    return {"k": k == 2 ** (n - 1) + 1, "nonneg": all(x >= 0 for x in num + den), "D0": den[0] > 0,
            "upper": all(x >= 0 for x in up), "lower": all(x >= 0 for x in lo) and bool(lo)}


_CACHE = {}


def _setup():
    if not _CACHE:
        fs = []
        for n in (N_STEP, N_STEP + 1):
            num, den = (_tr(x) for x in fl.f_rational(n))
            Nf, Df = fo._horner(num), fo._horner(den)
            fs.append(((lambda N, D: (lambda t: N(t) / D(t)))(Nf, Df), {"C": C_up(n), "k": 2 ** (n - 1) + 1}))
        _CACHE.update(f1=fs[0][0], f2=fs[1][0], cs=(fs[0][1], fs[1][1]))
    return _CACHE


def I(j, a0, a1):
    """certified enclosure of Delta_7^(j)(alpha) over alpha in [a0, a1]: int (-ln t)^j t^-alpha (f_8 - f_7) dt."""
    from flint import acb, arb, ctx
    ctx.prec = fo.PREC
    S = _setup()
    f1, f2 = S["f1"], S["f2"]
    A0, A1 = fo._q(a0), fo._q(a1)
    A = arb((A0 + A1) / 2, (A1 - A0) / 2) if a0 != a1 else A0
    eps = arb(5) ** fo.EPS_EXP
    ball = acb(arb(eps / 2, eps / 2))
    fb = abs((f2(ball) - f1(ball)).real)
    q = 1 - A
    head = fb * eps ** q * fr._series(j, -eps.log(), q)

    def F(z, an):
        lz = z.log()
        return (-lz) ** j * (f2(z) - f1(z)) * (-A * lz).exp()
    tot = arb(0)
    for m in range(fo.EPS_EXP, M):
        tot += acb.integral(F, arb(5) ** m, arb(5) ** (m + 1), rel_tol=arb(2) ** -TOL, abs_tol=arb(2) ** -(TOL + 30)).real
    T = arb(5) ** M
    tail = arb(0)
    for c in S["cs"]:
        C = arb(c["C"].numerator) / c["C"].denominator
        p = A0 + c["k"]
        assert p > 1
        tail += C * T ** (1 - p) * fr._series(j, T.log(), p - 1)
    return tot + arb(0, head.upper() + tail.upper())


def enclose(a0, a1, kind):
    from flint import arb
    c = (a0 + a1) / 2
    r = fo._q((a1 - a0) / 2)
    V2 = I(2, a0, a1)
    V1 = I(1, c, c)
    if kind == "slope":
        return V1 + V2 * arb(0, r)
    V0 = I(0, c, c)
    return V0 + V1 * arb(0, r) + V2 * arb(r * r / 2, r * r / 2) / 2


def certified(d, kind):
    """strict: True only if the whole enclosure is on the required side of 0."""
    if kind in ("pos", "slope"):
        return bool(d.lower() > 0)
    return bool(d.upper() < 0)


def adapt(a0, a1, kind, depth=0):
    d = enclose(a0, a1, kind)
    if certified(d, kind):
        b = d.lower() if kind in ("pos", "slope") else d.upper()
        return [(a0, a1, float(b.mid()), depth)]
    if depth >= MAXD:
        raise RuntimeError(f"not certified ({kind}) on [{a0},{a1}]: {d.str(6, radius=True)}")
    m = (a0 + a1) / 2
    return adapt(a0, m, kind, depth + 1) + adapt(m, a1, kind, depth + 1)


def job(x):
    lo, hi, N, i, kind = x
    a0 = lo + (hi - lo) * i / N
    a1 = lo + (hi - lo) * (i + 1) / N
    try:
        return kind, adapt(a0, a1, kind)
    except RuntimeError as e:
        return kind, str(e)


def jobs():
    out = []
    for (lo, hi, N), kind in ((POS, "pos"),):
        out += [(lo, hi, N, i, kind) for i in range(N)]
    return out


def covered(cells, lo, hi):
    cells = sorted((a0, a1) for a0, a1, _, _ in cells)
    if not cells or cells[0][0] != lo or cells[-1][1] != hi:
        return False
    return all(cells[i][1] == cells[i + 1][0] for i in range(len(cells) - 1))


def main():
    from multiprocessing import Pool
    t0 = time.time()
    ok = True
    for n in range(1, NCHECK + 1):
        r = fs1_check(n)
        good = all(r.values())
        ok &= good
        print(f"FS.1 n={n}: k_n=2^(n-1)+1 {r['k']}, coeffs >= 0 {r['nonneg']}, D(0)>0 {r['D0']}, C_n D - t^k N >= 0 (all t>=0) {r['upper']}, "
              f"t^k N - c_n D >= 0 (t>=5^n) {r['lower']}  [{'OK' if good else 'FAIL'}]", flush=True)
    # negative control: a too-small constant must fail the coefficient test
    num, den = (_tr(x) for x in fl.f_rational(3))
    tn = fl._pmul([Fr(0)] * 5 + [Fr(1)], num)
    ctrl = all(x >= 0 for x in _tr(fl._padd(fl._pscale(den, Fr(1, 10 ** 6)), fl._pscale(tn, -1))))
    print("control: C = 1e-6 rejected for n=3:", not ctrl)
    ok &= not ctrl
    print(f"FS.1 checks {time.time() - t0:.1f} s", flush=True)
    J = jobs()
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    with Pool(workers) as pool:
        res = pool.map(job, J, chunksize=1)
    cells = {"neg": [], "pos": [], "slope": []}
    for kind, r in res:
        if isinstance(r, str):
            ok = False
            print("FAIL", r, flush=True)
            continue
        cells[kind] += r
    lab = {"neg": "Delta_7 <=", "pos": "Delta_7 >=", "slope": "Delta_7' >="}
    for kind in ("pos",):
        for a0, a1, b, dep in sorted(cells[kind]):
            print(f"{kind.upper():5s} [{a0},{a1}] {lab[kind]} {b:.6g} (depth {dep})")
    for kind, (lo, hi, _) in (("pos", POS),):
        cov = covered(cells[kind], lo, hi)
        ok &= cov
        bs = [b for _, _, b, _ in cells[kind]]
        ext = min(bs) if bs else None
        print(f"{kind}: [{lo},{hi}] cells {len(cells[kind])}, covered {cov}, "
              f"{'max upper' if kind == 'neg' else 'min lower'} bound {ext}")
    print(f"Delta_7 > 0 on [{POS[0]}, {POS[1]}]: no zero there; beta_7 (if any) < {float(POS[0])}" if ok else "Delta_7 > 0 NOT certified")
    print(f"runtime {time.time() - t0:.1f} s")
    print("FT certified" if ok else "FT FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
