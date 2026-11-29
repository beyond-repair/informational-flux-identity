#!/usr/bin/env python3
"""Theorem FJ: kappa_n(alpha) < 0 at EVERY level n >= 1 and every alpha in (0,1), with an explicit bound.

Setting: Assumption BA (README) and Theorems BA/BB (notation of scripts/mesh_maxwell_limit.py): level-n gasket,
G = (L^alpha)^+, v = e_a - e_b, R_n = v^T G v, sigma_n = (1/2) v^T L^(1-alpha) v, Y_n = G_{p'c'} - G_{p'c''},
kappa_n = 2^n (4/R_n^2)(3 Y_n - sigma_n)   (BB.1; D = kappa_n * sum_c (d_c - dbar)^2 (P_c - Pbar)).

Theorem FJ (this script exits 1 on any failure):
  FJ.1 (THEOREM, uses BB.2): 0 < Y_n <= 5^-n R_n / 2 for every alpha in (0,1) (BB.2, decimation product).
  FJ.2 (THEOREM): let theta_n = the smallest eigenvalue of L_n on whose eigenvector v = e_a - e_b has weight (v is
       orthogonal to the constants, so theta_n > 0).  Then v^T L^(1-alpha) v = sum lam^(1-a) c^2 >= theta_n sum lam^(-a) c^2,
       i.e. sigma_n >= theta_n R_n / 2.
  FJ.3 (THEOREM; uses only the AQ/BB recursion, symbolically checked in BB): theta_n >= g^n(3) > 3.486 * 5^-n for n >= 1,
       g(t) = (5 - sqrt(25-4t))/2 = t/(5-g(t)) >= t/5.  Proof: r_n(s) = (1/2) v^T (L_n+s)^-1 v = (1/2) sum c_k^2/(lam_k+s) has
       positive residues, so it is analytic on (-theta_n, oo).  r_0 = 1/(3+s): theta_0 = 3.  Recursion
       r_(n+1)(s) = (2+s)(5+s) r_n(p(s)) / ((6+s) - 2 p(s) r_n(p(s))), p(s) = s(s+5).  If -g(theta_n) < s < 0 then
       -theta_n < p(s) < 0 (p(s) > 5s... exactly |p(s)| = |s|(5-|s|) < theta_n), r_n(p(s)) is finite, and
       p r_n(p) = (1/2) sum c^2 p/(lam+p) <= 0 because lam + p > 0.  So the denominator is >= 6+s > 0 and r_(n+1) is analytic
       there: theta_(n+1) >= g(theta_n).  Since g(3) = (5-sqrt13)/2 = 0.69722 and g(t) >= t/5, theta_n >= 5^(1-n) g(3) = 3.4861 * 5^-n.
  FJ.4 (THEOREM): 3 Y_n <= (3/2) 5^-n R_n, sigma_n >= 1.7430 * 5^-n R_n, hence 0.2430 * 5^-n R_n < sigma_n - 3 Y_n and
       kappa_n(alpha) <= -4 * 0.243 * (2/5)^n / R_n < 0 for every n >= 1 and every alpha in (0,1).
  OBSERVED (floats): 5^n theta_n = 8.49, 14.26, 16.8, 17.7, 18.0, 18.03 (n=1..6), so the constant 3.486 is far from sharp.
The sign is a discrete Newton's-third-law defect of the one-sided corner gradient on the mesh (Kept Failure BA.1),
NOT thrust and not a flux.  Not a field solver.
"""
from __future__ import annotations

import math
import sys
import time

import numpy as np

FAILS: list[str] = []


def check(cond: bool, msg: str) -> None:
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAILS.append(msg)


def gasket(n):
    """Level-n combinatorial gasket: integer Laplacian, corners (a,b,c), neighbours pb (toward b), pc of corner a."""
    N = 2**n

    def tri(a, b, c, k):
        if k == 0:
            return [(a, b, c)]
        ab = ((a[0] + b[0]) // 2, (a[1] + b[1]) // 2)
        bc = ((b[0] + c[0]) // 2, (b[1] + c[1]) // 2)
        ca = ((c[0] + a[0]) // 2, (c[1] + a[1]) // 2)
        return tri(a, ab, ca, k - 1) + tri(ab, b, bc, k - 1) + tri(ca, bc, c, k - 1)

    idx, E = {}, set()
    for t in tri((0, 0), (N, 0), (0, N), n):
        for p in t:
            idx.setdefault(p, len(idx))
        for i in range(3):
            for j in range(i + 1, 3):
                E.add(tuple(sorted((idx[t[i]], idx[t[j]]))))
    L = np.zeros((len(idx), len(idx)))
    for u, v in E:
        L[u, v] -= 1
        L[v, u] -= 1
        L[u, u] += 1
        L[v, v] += 1
    a, b, c = idx[(0, 0)], idx[(N, 0)], idx[(0, N)]
    pb, pc = idx[(1, 0)], idx[(0, 1)]
    return L, (a, b, c), pb, pc


def level_laplacian(n):
    return gasket(n)[0]


def rec_r(n, s):
    """r_n(s) from r_0 = 1/(3+s) and r_(k+1)(z) = (2+z)(5+z) r_k(p z)/((6+z) - 2 p(z) r_k(p z)) (AQ/BB)."""
    o = [s]
    for _ in range(n):
        o.append(o[-1] * (o[-1] + 5))
    r = 1 / (3 + o[n])
    for k in range(n - 1, -1, -1):
        z = o[k]
        r = (2 + z) * (5 + z) * r / ((6 + z) - 2 * z * (5 + z) * r)
    return r


def dense_level(n, al):
    """R_n, sigma_n, Y_n (floats; notation of BB) at the level-n gasket."""
    L, (a, b, c), pb, pc = gasket(n)
    w, V = np.linalg.eigh(L)
    keep = np.arange(len(w)) > 0
    w[0] = 1.0
    G = (V * np.where(keep, w ** -al, 0.0)) @ V.T
    Lb = (V * np.where(keep, w ** (1 - al), 0.0)) @ V.T
    return dict(R=G[a, a] + G[b, b] - 2 * G[a, b], sig=Lb[a, a] - Lb[a, b], Y=G[pb, b] - G[pb, c])


def lambda_min(n):
    w = np.linalg.eigvalsh(level_laplacian(n))
    assert abs(w[0]) < 1e-9 and w[1] > 1e-6
    return w[1], w


def main(levels=6) -> int:
    t0 = time.time()
    try:                          # optional: BB's sympy re-check of the recursion steps (not needed by CI)
        sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
        import mesh_maxwell_limit as bb

        bb.FAILS.clear()
        bb.symbolic_checks()
        check(not bb.FAILS, "BB symbolic recursion checks (r_(n+1) step used in FJ.3) pass")
    except ImportError:
        print("skip BB symbolic checks (sympy/mpmath not installed)")
    g3 = (5 - math.sqrt(13)) / 2
    check(abs(g3 * (5 - g3) - 3) < 1e-14 and 5 * g3 > 3.486, f"g(3) = {g3:.6f}, 5 g(3) = {5 * g3:.5f} > 3.486")
    for n in range(1, levels + 1):
        lam, w = lambda_min(n)
        L = level_laplacian(n)
        C_ = gasket(n)[1]
        va = np.zeros(len(w)); va[C_[0]] = 1; va[C_[1]] = -1
        ww, VV = np.linalg.eigh(L)
        cc = VV.T @ va
        theta = min(ww[k] for k in range(len(ww)) if abs(cc[k]) > 1e-9)
        check(theta > 3.486 * 5.0**-n and lam <= theta + 1e-12,
              f"FJ.3 n={n}: theta_n = {theta:.6g}, 5^n theta_n = {theta * 5**n:.4f} > 3.486 (N={len(w)})")
        # recursion identity r_n(s) = 1/2 v^T (L+s)^-1 v at negative s above -theta_n
        for sv in (-0.5 * theta, -0.9 * theta, 0.7):
            direct = 0.5 * float(np.sum(cc**2 / (ww + sv)))
            rec = float(rec_r(n, sv))
            check(abs(direct - rec) < 1e-8 * abs(direct), f"  r_{n}({sv:.4g}) recursion = spectral sum ({direct:.8g})")
        lam = theta
        for al in (0.05, 0.2, 0.45, 0.6, 0.7, 0.9, 0.99):
            if n >= 6 and al not in (0.45, 0.9):
                continue
            d = dense_level(n, al)
            R, sig, Y = d["R"], d["sig"], d["Y"]
            kap = 2**n * 4 / R**2 * (3 * Y - sig)
            good = (0 < Y <= 5.0**-n * R / 2 and sig >= lam * R / 2 * (1 - 1e-12) and sig - 3 * Y > 0.243 * 5.0**-n * R
                    and kap <= -4 * 0.243 * 0.4**n / R and kap < 0)
            check(good, f"FJ.1-FJ.4 n={n} alpha={al}: kappa={kap:.6g} <= {-4 * 0.243 * 0.4**n / R:.6g}, "
                        f"sigma/(3Y)={sig / (3 * Y):.3f}")
    # recorded certified values (BA) at 0.45
    for n, k in ((1, -4.0427396046867839), (2, -6.6139165202761608), (3, -10.738239541819965), (4, -18.526339511158477)):
        d = dense_level(n, 0.45)
        kap = 2**n * 4 / d["R"] ** 2 * (3 * d["Y"] - d["sig"])
        check(abs(kap - k) < 1e-8 * abs(k), f"kappa_{n}(0.45) = {kap:.10f} matches BA's certified {k}")
    print(f"elapsed {time.time() - t0:.1f}s")
    print("ALL OK" if not FAILS else f"{len(FAILS)} FAILURES")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
