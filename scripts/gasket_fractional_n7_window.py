#!/usr/bin/env python3
"""Theorem FW: Delta_7 = G_8 - G_7 closed on its whole window (FU's kept limit 'zero count for n >= 7 below -15/2', case n = 7; FT's 'beta_7 OPEN').

Setting (FL/FS/FU): G_n(alpha) = int_0^oo t^-alpha f_n dt, f_n > 0 from FL's product form, finite exactly on (-2^(n-1), 1) (FS.2), K = 2^(n-1) = 64 at n = 7,
  Delta_7 = G_8 - G_7 real-analytic on (-64, 1), derivatives under the integral (FS.2).
Known before FW: FU.1 Delta_7 < 0 on (-64, -64 + eps_7], eps_7 = 0.0168318 (exact rational 1/(inv_r(7) + L(7)));
  FT.1 Delta_7 > 0 on [-15/2, -3]; FL.2 on [-3, -1]; FF on [-1, 1);  FU.2: odd number of zeros of Delta_7 in (-64 + eps_7, -15/2).
FW.1 (THEOREM, arb 256 bit; FU.3's MONO cells and FS/FT's Taylor/Lagrange cells with FS.1 tails, reused by import, no edits):
  NEG    Delta_7 < 0 on [-64 + eps_7, -41/4]   (FU-style partition: dyadic cells next to the pole, then width 1/4; MONO or Taylor, bisect if needed);
  SLOPE  Delta_7' > 0 on [-41/4, -81/8]        (Taylor enclosure of the first derivative, FS.2 derivative under the integral);
  POS    Delta_7 > 0 on [-81/8, -15/2]          (Taylor cells, initial width 1/8).
  A cell counts only if its WHOLE enclosure is strictly on the required side of 0; coverage of each interval is checked exactly with rational endpoints, no gaps;
  the three intervals and FU.1 / FT.1 join at the identical rationals -64 + eps_7, -41/4, -81/8, -15/2.  Strict endpoint tests: Delta_7(-41/4) < 0 and Delta_7(-81/8) > 0
  by point enclosures.
FW.2 (THEOREM, from FW.1, FU.1, FT.1, FL.2, FF): Delta_7 has exactly one zero beta_7 on its whole window (-64, 1), beta_7 in (-41/4, -81/8), simple;
  Delta_7 < 0 on (-64, beta_7), > 0 on (beta_7, 1).
OBSERVED (floats/mpmath, not certified): beta_7 ~ -10.1907109; Delta_7(-41/4) ~ -3.957e27, Delta_7(-81/8) ~ 1.412e27, Delta_7' ~ 1.03e29 .. 8.70e27 on [-41/4, -81/8].
Functions on a graph, not a flux. Nothing here is thrust. No Psi_info; Stage 2 still blocked.
"""
from __future__ import annotations
import os
import sys
import time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import gasket_fractional_below_minus3_n5 as fr  # noqa: E402
import gasket_fractional_below_minus3_n7 as ft  # noqa: E402
import gasket_fractional_pole_side_failure as fu  # noqa: E402

N = 7
K = 2 ** (N - 1)
LO = -K + fu.eps(N)          # FU.1's right end at n = 7
A = Fr(-41, 4)               # NEG ends, SLOPE starts
B = Fr(-81, 8)               # SLOPE ends, POS starts
END = Fr(-15, 2)             # FT.1's left end
SLOPE_N = 4                  # initial SLOPE cells of width 1/32
POS_W = Fr(1, 8)
MAXD = int(os.environ.get("FW_MAXD", "7"))
MONO_FIRST = Fr(-20)         # NEG cells with x1 <= -20 try MONO first (G_8 negligible there), else Taylor first


def neg_partition():
    """FU.partition at n = 7 with END replaced by A: dyadic cells -64 + eps_7 2^j up to -64 + 1/2, then width 1/4 up to A."""
    e = fu.eps(N)
    pts = [LO]
    d = e
    while -K + 2 * d < -K + Fr(1, 2):
        d *= 2
        pts.append(-K + d)
    x = -K + Fr(1, 2)
    while x < A:
        pts.append(x)
        x += Fr(1, 4)
    assert x == A
    pts.append(A)
    return [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]


def slope_partition():
    return [(A + (B - A) * i / SLOPE_N, A + (B - A) * (i + 1) / SLOPE_N) for i in range(SLOPE_N)]


def pos_partition():
    n = (END - B) / POS_W
    assert n.denominator == 1
    return [(B + POS_W * i, B + POS_W * (i + 1)) for i in range(int(n))]


def neg_cell(x0, x1, depth=0):
    assert x0 < x1
    if x1 <= MONO_FIRST:
        tries = ("mono", "taylor") if fu.taylor_ok(N, x0) else ("mono",)
    else:
        tries = ("taylor", "mono") if fu.taylor_ok(N, x0) else ("mono",)
    for how in tries:
        d = ft.enclose(x0, x1, "neg") if how == "taylor" else fu.mono(N, x0, x1)
        if bool(d.upper() < 0):
            return [(x0, x1, float(d.upper()), depth, how)]
    if depth >= MAXD:
        raise RuntimeError(f"neg not certified on [{x0},{x1}]: {d.str(6, radius=True)}")
    m = (x0 + x1) / 2
    return neg_cell(x0, m, depth + 1) + neg_cell(m, x1, depth + 1)


def taylor_cell(x0, x1, kind, depth=0):
    d = ft.enclose(x0, x1, kind)
    if ft.certified(d, kind):
        return [(x0, x1, float(d.lower()), depth, "taylor")]
    if depth >= MAXD:
        raise RuntimeError(f"{kind} not certified on [{x0},{x1}]: {d.str(6, radius=True)}")
    m = (x0 + x1) / 2
    return taylor_cell(x0, m, kind, depth + 1) + taylor_cell(m, x1, kind, depth + 1)


def endpoint(x):
    """strict point enclosure of Delta_7(x)."""
    from flint import arb  # noqa: F401
    return ft.I(0, x, x)


def job(args):
    kind, x0, x1 = args
    t = time.time()
    try:
        if kind == "neg":
            r = neg_cell(x0, x1)
        elif kind in ("slope", "pos"):
            r = taylor_cell(x0, x1, kind)
        else:
            d = endpoint(x0)
            good = bool(d.upper() < 0) if kind == "endA" else bool(d.lower() > 0)
            r = [(x0, x0, float(d.mid()), 0, "point")] if good else f"{kind}: Delta_7({x0}) = {d.str(6, radius=True)} not strict"
        return kind, r, time.time() - t
    except RuntimeError as e:
        return kind, str(e), time.time() - t


def covered(cells, lo, hi):
    cells = sorted((a, b) for a, b, *_ in cells)
    if not cells or cells[0][0] != lo or cells[-1][1] != hi:
        return False
    return all(cells[i][1] == cells[i + 1][0] for i in range(len(cells) - 1))


def joins():
    """exact-rational bookkeeping: the pieces meet at identical rationals and fit FU.1 / FT.1."""
    return (LO == -64 + 1 / (fu.inv_r(7) + fu.L(7)) and LO < A < B < END and END == ft.POS[0]
            and neg_partition()[0][0] == LO and neg_partition()[-1][1] == A
            and slope_partition()[0][0] == A and slope_partition()[-1][1] == B
            and pos_partition()[0][0] == B and pos_partition()[-1][1] == END
            and covered(neg_partition(), LO, A) and covered(slope_partition(), A, B) and covered(pos_partition(), B, END))


# ---- CI sanity (non-rigorous floats, FR's Simpson) ----
FLOAT_NEG = (-20.0, -14.0, -12.0, -11.0, -10.5, -10.25)
FLOAT_POS = (-10.125, -10.0, -9.5, -9.0, -8.5, -8.0, -7.5)
FLOAT_SLOPE = (-10.25, -10.21875, -10.1875, -10.15625, -10.125)


def float_beta(lo=-10.25, hi=-10.125, it=40):
    """OBSERVED float bisection for beta_7 (not certified)."""
    for _ in range(it):
        m = (lo + hi) / 2
        if fr.float_delta(m, n=N) < 0:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2


def main():
    from multiprocessing import Pool
    t0 = time.time()
    ok = True
    r = fu.exact_checks(N)
    ok &= all(r.values())
    print(f"FU.1 n=7 exact checks {r}", flush=True)
    for n in (7, 8):
        r = ft.fs1_check(n)
        ok &= all(r.values())
        print(f"FS.1 n={n} exact checks {r}", flush=True)
    j = joins()
    ok &= j
    print(f"joins: LO = -64 + eps_7 = {float(LO):.10f}, A = {A}, B = {B}, END = {END} (= FT.1 left end), partitions gap-free: {j}", flush=True)
    print(f"exact checks {time.time() - t0:.1f} s", flush=True)
    J = [("endA", A, A), ("endB", B, B)] + [("slope", a, b) for a, b in slope_partition()] + [("pos", a, b) for a, b in pos_partition()]
    J += [("neg", a, b) for a, b in reversed(neg_partition())]
    print(f"jobs: {len(J)} (neg {len(neg_partition())}, slope {SLOPE_N}, pos {len(pos_partition())}, 2 endpoints)", flush=True)
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    cells = {"neg": [], "slope": [], "pos": [], "endA": [], "endB": []}
    done = 0
    with Pool(workers) as pool:
        for kind, r, dt in pool.imap_unordered(job, J, chunksize=1):
            done += 1
            if isinstance(r, str):
                ok = False
                print(f"[{done}/{len(J)}] FAIL {r} ({dt:.0f} s)", flush=True)
                continue
            cells[kind] += r
            print(f"[{done}/{len(J)}] {kind} [{float(r[0][0]):.8f},{float(r[-1][1]):.8f}] {len(r)} cell(s), bound {r[0][2]:.4g} ({dt:.0f} s, {time.time() - t0:.0f} s total)", flush=True)
    lab = {"neg": "Delta_7 <=", "slope": "Delta_7' >=", "pos": "Delta_7 >="}
    for kind, lo, hi in (("neg", LO, A), ("slope", A, B), ("pos", B, END)):
        cs = sorted(cells[kind])
        for a, b, u, dep, how in cs:
            print(f"FW.1 {kind:5s} {how:6s} [{float(a):.8f},{float(b):.8f}] {lab[kind]} {u:.4g} (depth {dep})")
        cov = covered(cs, lo, hi)
        ok &= cov
        ext = (max if kind == "neg" else min)(c[2] for c in cs) if cs else None
        extra = f" (mono {sum(c[4] == 'mono' for c in cs)}, taylor {sum(c[4] == 'taylor' for c in cs)})" if kind == "neg" else ""
        print(f"FW.1 {kind}: [{lo},{hi}] cells {len(cs)}{extra}, covered {cov}, {'max upper' if kind == 'neg' else 'min lower'} bound {ext}", flush=True)
    for kind, x, s in (("endA", A, "< 0"), ("endB", B, "> 0")):
        good = len(cells[kind]) == 1
        ok &= good
        print(f"FW.1 endpoint Delta_7({x}) {s}: {good} (mid {cells[kind][0][2]:.6g})" if good else f"FW.1 endpoint Delta_7({x}) {s}: FAILED")
    if ok:
        print(f"FW.2: beta_7 in ({A}, {B}) = ({float(A)}, {float(B)}) is the only zero of Delta_7 on (-64, 1), simple")
    print(f"runtime {time.time() - t0:.1f} s")
    print("FW certified" if ok else "FW FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
