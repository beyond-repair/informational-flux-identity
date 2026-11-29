#!/usr/bin/env python3
"""Theorem FR: the n = 5 step below -3.  Sign of Delta_5 = G_6 - G_5 on [-15/2, -3] (FQ's kept limit 'n >= 5 steps below -3').

Setting: G_n(alpha) = int_0^oo t^-alpha f_n dt, f_n = N_n/D_n exact rational (FL), finite exactly on (-2^(n-1), 1) for n <= 6 (FN.3);
  Delta_5 = G_6 - G_5 = D_5 - D_6 is holomorphic on -16 < Re alpha < 1 with all derivatives under the integral (FE.3):
  Delta_5^(j)(alpha) = int_0^oo (-ln t)^j t^-alpha (f_6 - f_5) dt =: I_j(alpha).

Evaluator I_j(A), A an arb point or ball (python-flint arb, 256 bit):
  head t <= eps = 5^-30:  |int_0^eps| <= sup_[0,eps] |f_6 - f_5| (Arb ball) * eps^q sum_i j!/(j-i)! L^(j-i)/q^(i+1),  L = -ln eps, q = 1 - A;
  blocks [5^m, 5^(m+1)], m = -30..M-1 (M = 60): acb.integral (rigorous);
  tail t >= T = 5^M >= T_n:  |f_n| <= C_n t^-k_n (FN.2) gives sum_n C_n T^(1-p) sum_i j!/(j-i)! (ln T)^(j-i)/(p-1)^(i+1), p = a0 + k_n
  (worst alpha = a0, the lower end of the cell, since t > 1).
Cell test (Taylor with Lagrange remainder, a real-analytic real function on a real interval), cell [a0,a1], c = midpoint, r = half width:
  VALUE cells:  Delta_5(alpha) in I_0(c) + I_1(c) [-r, r] + (1/2) I_2([a0,a1]) [0, r^2]       (ball arithmetic)
  SLOPE cells:  Delta_5'(alpha) in I_1(c) + I_2([a0,a1]) [-r, r]
  A cell is certified ONLY if the whole enclosure is on the required side of 0 (lower endpoint > 0 for POS / SLOPE, upper endpoint < 0 for NEG);
  otherwise it is bisected (depth <= MAXD); if still not certified the run FAILS (exit 1).  No midpoint signs.
  Coverage of each range by the certified cells is checked exactly (rational endpoints, no gaps).
FR.1 NEG on [-15/2, -41/8];  FR.2 POS on [-81/16, -3];  FR.3 SLOPE (Delta_5' > 0) on [-41/8, -81/16];
FR.4 (consequence) Delta_5 has exactly one zero beta_5 on [-15/2, -3], in (-41/8, -81/16), simple: G_6 < G_5 on [-15/2, beta_5), G_6 > G_5 on (beta_5, -3].
Functions on a graph, not a flux. Nothing here is thrust. No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations
import math
import os
import sys
import time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_below_minus3_crossing as fo  # noqa: E402

N_STEP = 5
M = 60
TOL = 34
MAXD = int(os.environ.get("FR_MAXD", "6"))
NEG = (Fr(-15, 2), Fr(-41, 8), 38)     # (lo, hi, initial cells of width 1/16): Delta_5 < 0
POS = (Fr(-81, 16), Fr(-3), 33)        # Delta_5 > 0
SLOPE = (Fr(-41, 8), Fr(-81, 16), 4)   # Delta_5' > 0

_CACHE = {}


def _setup():
    if not _CACHE:
        f1, k1, c1 = fo.make(N_STEP)
        f2, k2, c2 = fo.make(N_STEP + 1)
        assert 5 ** M >= max(c1["T"], c2["T"])
        _CACHE.update(f1=f1, f2=f2, cs=(c1, c2))
    return _CACHE


def _series(j, L, q):
    """sum_{i=0..j} j!/(j-i)! L^(j-i) / q^(i+1): int_0^eps (-ln t)^j t^-a dt = eps^q * _series(j, -ln eps, 1-a) (eps < 1, a < 1);
    int_T^oo (ln t)^j t^-p dt = T^(1-p) * _series(j, ln T, p-1) (T > 1, p > 1)."""
    s = 0
    for i in range(j + 1):
        s += (math.factorial(j) // math.factorial(j - i)) * L ** (j - i) / q ** (i + 1)
    return s


def I(j, a0, a1):
    """certified enclosure of Delta_5^(j)(alpha) over alpha in [a0, a1] (a0 = a1 allowed): int (-ln t)^j t^-alpha (f_6 - f_5) dt."""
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
    head = fb * eps ** q * _series(j, -eps.log(), q)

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
        tail += C * T ** (1 - p) * _series(j, T.log(), p - 1)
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
    for (lo, hi, N), kind in ((NEG, "neg"), (POS, "pos"), (SLOPE, "slope")):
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
    J = jobs()
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    with Pool(workers) as pool:
        res = pool.map(job, J, chunksize=1)
    ok = True
    cells = {"neg": [], "pos": [], "slope": []}
    for kind, r in res:
        if isinstance(r, str):
            ok = False
            print("FAIL", r, flush=True)
            continue
        cells[kind] += r
    lab = {"neg": "Delta_5 <=", "pos": "Delta_5 >=", "slope": "Delta_5' >="}
    for kind in ("neg", "pos", "slope"):
        for a0, a1, b, dep in sorted(cells[kind]):
            print(f"{kind.upper():5s} [{a0},{a1}] {lab[kind]} {b:.6g} (depth {dep})")
    for kind, (lo, hi, _) in (("neg", NEG), ("pos", POS), ("slope", SLOPE)):
        cov = covered(cells[kind], lo, hi)
        ok &= cov
        bs = [b for _, _, b, _ in cells[kind]]
        ext = (max(bs) if kind == "neg" else min(bs)) if bs else None
        print(f"{kind}: [{lo},{hi}] cells {len(cells[kind])}, covered {cov}, "
              f"{'max upper' if kind == 'neg' else 'min lower'} bound {ext}")
    print(f"beta_5 in ({SLOPE[0]}, {SLOPE[1]}) = ({float(SLOPE[0])}, {float(SLOPE[1])}), unique and simple on [{NEG[0]}, {POS[1]}]" if ok else "beta_5 NOT certified")
    print(f"runtime {time.time() - t0:.1f} s")
    print("FR certified" if ok else "FR FAILED")
    return 0 if ok else 1


# ---- CI sanity (non-rigorous floats; overflow-safe evaluation of f_n through FL's product form) ----
def f_float(n, t):
    """f_n(t) in floats via FL's product form (Z_0 = 5^-n t, Z_(k+1) = Z_k (Z_k + 5), P = prod (5/3)(Z+3)/(Z+5),
    1/R = 3P + (t/2) 3^-n (1 + (3/5)^n P), f_n = 1/((1/R) 2 (5 + Z_(n-1))))."""
    Z = t / 5 ** n
    P = 1.0
    for k in range(n):
        P *= (5 / 3) * ((Z + 3) / (Z + 5) if Z < 1e150 else 1.0)
        if k < n - 1:
            Z = Z * (Z + 5) if Z < 1e150 else math.inf
    iR = 3 * P + (t / 2) * 3.0 ** -n * (1 + (3 / 5) ** n * P)
    return 1.0 / (iR * 2 * (5 + Z))


def float_delta(a, n=N_STEP, d=0, lo=1e-12, hi=1e14, N=2000):
    """Simpson in log t of int (-ln t)^d t^-a (f_(n+1) - f_n) dt (non-rigorous sanity)."""
    x0, x1 = math.log(lo), math.log(hi)
    h = (x1 - x0) / N
    s = 0.0
    for i in range(N + 1):
        x = x0 + i * h
        t = math.exp(x)
        s += (1 if i in (0, N) else (4 if i % 2 else 2)) * (-x) ** d * t ** (1 - a) * (f_float(n + 1, t) - f_float(n, t))
    return s * h / 3


if __name__ == "__main__":
    sys.exit(main())
