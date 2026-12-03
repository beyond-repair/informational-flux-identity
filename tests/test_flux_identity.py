"""Sweep-168: lock the rectangle identity without rewriting witness.json.

Written as unittest.TestCase so the CI command
`python -m unittest tests/test_flux_identity.py` collects these checks
(plain test functions are invisible to unittest, which then exits 5 with
"NO TESTS RAN"). pytest collects the same cases.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import flux_identity as fi


class RectangleIdentityTests(unittest.TestCase):
    def test_divergence_free_witness_matches_readme(self):
        p = fi.potential()
        fx, fy = fi.fluxes(p)
        ledger = fi.ledger(fx, fy)
        self.assertEqual(ledger["div_max_abs"], 0)
        self.assertEqual(ledger["div_sum"], 0)
        self.assertEqual(ledger["net"], 0)
        self.assertEqual(ledger["signed"], {"left": 0, "right": 11, "bottom": -2, "top": -9})
        self.assertEqual(ledger["absolute"], {"left": 0, "right": 349, "bottom": 2, "top": 15})
        self.assertEqual(ledger["absolute_total"], 366)

    def test_theorem_a_on_random_integer_flux(self):
        rng = np.random.default_rng(168)
        fx = rng.integers(-5, 6, size=(8, 7), dtype=np.int64)
        fy = rng.integers(-5, 6, size=(7, 8), dtype=np.int64)
        div = fi.divergence(fx, fy)
        signed = int(fx[-1, :].sum() - fx[0, :].sum() + fy[:, -1].sum() - fy[:, 0].sum())
        self.assertEqual(int(div.sum()), signed)

    def test_boundary_source_matches_added_edge(self):
        p = fi.potential()
        fx, fy = fi.fluxes(p)
        fx = fx.copy()
        fx[-1, 3] = fx[-1, 3] + 17
        sourced = fi.ledger(fx, fy)
        self.assertEqual(sourced["div_sum"], 17)
        self.assertEqual(sourced["net"], 17)



class CornerMobiusFloatTests(unittest.TestCase):
    def test_theorem_eb_mobius_floats(self):
        """Theorem EB (OBSERVED part, numpy only): u_k = 1/(1 - delta_N^(k)) is linear in rho^-k up to O(5^-0.65k), so
        rho^k (u_k - u_(k+1)) / ((1 - 1/rho) u_oo) -> nu_0.8 (AZ (3): -0.72744538...) for N = 1 and N = 2 alike."""
        import gasket_fractional_corner_limit_mobius as eb

        rows = eb.nu_from_levels(0.8, (1, 2), (16, 22), 120)
        v1, v2 = rows[1][-1][1], rows[2][-1][1]
        self.assertLess(abs(v1 - v2), 1e-8)                      # N-independent
        self.assertLess(abs(v1 - (-0.7274453844421553)), 2e-6)  # AZ's nu (float quadrature bias ~5e-7)
        self.assertLess(abs(rows[1][-1][1] - v1), abs(rows[1][0][1] - v1) + 1e-15)
        self.assertLess(abs(rows[1][0][1] - v1), 2e-6)

class CornerRemainderFloatTests(unittest.TestCase):
    def test_theorem_ec_remainder_floats(self):
        """Theorem EC (OBSERVED part + exponent bookkeeping, numpy only): w_k = (u_(k+1) - u_(k+2)) - (u_k - u_(k+1))/rho kills
        EB.1's Moebius part, and w_(k+1)/w_k -> 1/3 (R_n ~ 3^-n); EC's proved threshold for the third term is 4 gamma/3 = 0.910142."""
        import math
        import gasket_fractional_corner_remainder_sharp as ec

        g = math.log(3) / math.log(5)
        self.assertAlmostEqual(4 * g / 3, 0.9101415926, places=9)
        self.assertLess(5 ** (3 * 0.9) / 27, 3)                   # rho(0.9)^3 < 3: third term now proved at 0.9
        self.assertGreater(5 ** (3 * 0.95) / 27, 3)               # rho(0.95)^3 > 3: not claimed
        ce = 2 * 0.6031 * 5.2**g / 6
        K1 = 0.2 ** (1 - g) * 16.6 / 30 + 2 * ce / (1 - 0.2**g * ce)
        self.assertLess(abs(K1 - 1.893324), 1e-5)                 # EC.1's constant (floats)
        for al in (0.8, 0.95):
            rows = ec.w_ratios(al, 1, (14, 16))
            self.assertLess(abs(rows[-1][1] - 1 / 3), 3e-3)
            self.assertLess(abs(rows[-1][1] - 1 / 3), abs(5**al / 9 - 1 / 3))  # not rho/3: the Moebius part is gone


class CornerRemainderLowerFloatTests(unittest.TestCase):
    def test_theorem_ed_remainder_lower_floats(self):
        """Theorem ED (numpy only): ED.2's constant ell_alpha (lower Riemann sum, floats) is positive and increasing in alpha,
        U(x1) = 2, the J-term thresholds rho^J < 3 <=> alpha < (J+1) gamma/J, and the floats of ED.5 sit above ED.2's bounds
        (Mt-increments (3/rho)^k (Mt_(k+1) - Mt_k) ~ 0.295 >= ell_0.8, (3/rho)^n eps_n ~ 0.74 >= L_0.8 > 0)."""
        import math
        import gasket_fractional_corner_remainder_lower as ed

        g = math.log(3) / math.log(5)
        x1 = 0.4 * math.exp(-0.1)
        self.assertAlmostEqual(5 * x1 * math.exp(5 * x1 * math.exp(0.1) / 20), 2.0, places=12)
        for J, thr in ((3, 4 * g / 3), (4, 5 * g / 4)):
            self.assertLess((5 ** (thr - 1e-9) / 3) ** J, 3)
            self.assertGreater((5 ** (thr + 1e-9) / 3) ** J, 3)
        lg, l8, l95 = ed.ell_float(g), ed.ell_float(0.8), ed.ell_float(0.95)
        self.assertGreater(lg, 0.0016681)
        self.assertLess(lg, l8)
        self.assertLess(l8, l95)
        L8 = 3 * l8 / (2 * (1 - 5**0.8 / 9))
        self.assertGreater(L8, 0.005532)
        rows, Cp = ed.float_increments(0.8, (4, 6))
        self.assertLess(abs(Cp + 4.658677573), 2e-5)            # C' = -Mt_oo rho/(rho-1) (ED.1) vs AZ (3)
        for n, d, e in rows:
            self.assertGreater(d, l8)
            self.assertGreater(e, L8)
            self.assertLess(abs(d - 0.297), 0.01)
            self.assertLess(abs(e - 0.746), 0.01)


class CornerRemainderLimitFloatTests(unittest.TestCase):
    def test_theorem_ee_remainder_limit_floats(self):
        """Theorem EE (numpy only): the limit formulas d* = (1/3) int x^(1-a) D (G + Gh), e* = 3 d*/(2(1-rho/3)) and kappa_N
        (floats, trapezoid in log x) sit inside EE.4's arb brackets at 0.8; the direct quadrature of (3/rho)^k (Mt_(k+1) - Mt_k)
        approaches d*; u_0 - u_1 = (s+6)/(s+5); EB.1 + EE.3 reproduce EC.5's observed w_(k+1)/w_k."""
        import math
        import gasket_fractional_corner_remainder_limit as ee

        s = np.array([0.0, 0.3, 2.0, 50.0])
        beta = (s + 6) / ((s + 2) * (s + 5))
        u1 = beta * (3 + s * (s + 5)) - 2 * s / (2 + s)
        self.assertTrue(np.allclose(3 + s - u1, (s + 6) / (s + 5)))
        lf = ee.limits_float(0.8, Ns=(1, 2, 3), n_per=40)
        self.assertTrue(0.2950346 < lf["d"] < 0.2951296)
        self.assertTrue(0.7408653 < lf["e"] < 0.7411039)
        self.assertAlmostEqual(lf["e"], 3 * lf["d"] / (2 * (1 - 5**0.8 / 9)), places=14)
        for N, (lo, hi) in {1: (0.101641, 0.101739), 2: (0.91313, 0.914013), 3: (2.83752, 2.84026)}.items():
            self.assertTrue(lo < lf["kappa"][N] < hi)
        c8, c12 = ee.direct_increment_float(0.8, 8), ee.direct_increment_float(0.8, 12)
        self.assertLess(abs(c12 - lf["d"]), abs(c8 - lf["d"]))
        self.assertLess(abs(c12 - lf["d"]), 3e-4)
        self.assertGreater(c12, 0.005532 * 2 * (1 - 5**0.8 / 9) / 3)          # above ED.2's ell_0.8 bound
        al, nu = 0.8, -0.7274453844421553
        Dinf = 2.3964097039792205 / (2 * math.sin(math.pi * al) / math.pi)
        mod = ee.ec5_model(al, nu, Dinf, 0.03131 / -nu, lf["e"], lf["kappa"][1], (14, 16, 18, 20))
        for (_, r, _), o in zip(mod, (0.33637, 0.33541, 0.33475, 0.33426)):
            self.assertLess(abs(r - o), 3e-4)
        self.assertLess(abs(mod[-1][2] + 5.04), 0.05)


class CornerCriticalSignFloatTests(unittest.TestCase):
    def test_theorem_ef_critical_sign_floats(self):
        """Theorem EF (numpy only): EF.1's formulas D'_oo = int x^-a G, nu = -rho Mt_oo/((rho-1) D'_oo), 1 - delta_N = h_oo/D'_oo
        reproduce AZ (3)'s A_0.8, C_0.8, nu_0.8 and EA.4's C_delta(0.8, 1) in floats; at alpha = 4gamma/3 the floats of nu and
        S_N = -nu^3(1-delta_N) - varrho_N sit inside EF.3's arb brackets and |nu|^3 < e*/D'_oo (S_N < 0 for every N)."""
        import math
        import gasket_fractional_corner_critical_sign as ef

        q = np.array([0.0, 0.01, 1.0, 30.0, 1e4])
        self.assertTrue(np.all((1 + q / 5) * (1 + q / 2) >= (1 + 2 * q / 5) * (1 + q / 6)))     # omega^0 >= 1
        t = np.array([1e-9, 0.3, 7.0, 1e6])
        qq = 2 * t / (5 + np.sqrt(25 + 4 * t))
        self.assertTrue(np.allclose(qq * (qq + 5), t, rtol=1e-12))
        f8 = ef.critical_floats(0.8, Ns=(1,), n_per=40)
        kap = 2 * math.sin(math.pi * 0.8) / math.pi
        self.assertLess(abs(f8["nu"] + 0.7274453844421553), 1e-7)           # AZ (3)
        self.assertLess(abs(kap * f8["Dp"] - 2.3964097039792205), 1e-7)
        self.assertLess(abs(kap * f8["Cp"] + 1.7432571783920757), 1e-7)
        self.assertTrue(0.031293 < -f8["nu"] * f8["om"][1] < 0.031327)      # EA.4: C_delta = -nu (1 - delta_1)
        fc = ef.critical_floats(4 * ef.GAMMA / 3, n_per=40)
        self.assertTrue(-0.396698 < fc["nu"] < -0.3965332)
        self.assertGreater(fc["e"] / fc["Dp"], -fc["nu"] ** 3)
        for N, (lo, hi) in {1: (-0.0233127, -0.0232863), 2: (-0.174681, -0.174497), 3: (-0.454529, -0.454077),
                            6: (-4.69362, -4.68928), 10: (-89.0757, -88.9943)}.items():
            self.assertTrue(lo < fc["S"][N] < hi)


class CornerExplicitThresholdFloatTests(unittest.TestCase):
    def test_theorem_eg_explicit_threshold_floats(self):
        """Theorem EG (numpy only): the every-n lower bound 1/V_k0 <= R_k (k >= k0) holds against the exact recursion, c_lo(k0)
        sits below the direct quadrature of c_k at 0.8 and increases to EE's d*, and at alpha = 4gamma/3 the float L(2) clears
        |nu|^3 D'_oo (EF.3's upper end 0.06243 * 6.005766) with the margin the arb run certifies."""
        import math
        import gasket_fractional_corner_explicit_threshold as eg
        import gasket_fractional_corner_remainder_limit as ee

        x = np.array([1e-3, 0.3, 1.0, 4.0, 20.0, 150.0])
        for k0 in (1, 2, 4):
            V = eg.vplus_float(x, k0)[0]
            for k in (k0, k0 + 1, k0 + 5, k0 + 15):
                self.assertTrue(np.all(1 / V <= eg.rk_float(x, k) * (1 + 1e-12)))
        al = 4 * eg.GAMMA / 3
        L = {k0: eg.lower_float(al, k0, n=60)["L"] for k0 in (1, 2, 4, 8)}
        self.assertTrue(L[1] < L[2] < L[4] < L[8] < 0.7399065)             # below EF.3's e*(4gamma/3)
        self.assertGreater(L[2], 0.06243 * 6.005766 + 0.08)                  # L(2) > |nu|^3 D'_oo with margin
        self.assertLess(L[1], 0.06235 * 6.005548)                            # k0 = 1 alone does not suffice
        self.assertGreater(L[8], 0.739)
        for k in (2, 4):
            self.assertLess(eg.lower_float(0.8, k, n=60)["c"], ee.direct_increment_float(0.8, k, h=4e-3))


class CornerUniformThresholdFloatTests(unittest.TestCase):
    def test_theorem_eh_uniform_threshold_floats(self):
        """Theorem EH (numpy only): on a grid of [4gamma/3, 1) EF/EG's float routines give (3/rho^3)^2 |nu|^3 D'_oo < L(2) and an
        n = 1 bound < 0 (L(1) alone from about 0.92 on, the eta route below), |nu| decreasing to 0 as alpha -> 1, inside the
        arb cell brackets the script certifies."""
        import gasket_fractional_corner_uniform_threshold as eh

        al = [4 * eh.GAMMA / 3 + 1e-9, 0.92, 0.94, 0.96, 0.98, 0.995]
        rows = eh.survey_float(al)
        for r in rows:
            self.assertLess(r["f"] ** 2 * r["T"], r["L2"] - 0.1)
            self.assertLess(r["S11"], 0)
            self.assertLess(r["nu"], 0)
            self.assertLess(-r["nu"], r["rho"])
        self.assertGreater(rows[0]["f"] * rows[0]["T"], rows[0]["L1"])      # at 4gamma/3, n = 1 needs the eta term
        for r in rows[2:]:
            self.assertLess(r["f"] * r["T"], r["L1"])                       # from 0.94 on L(1) alone suffices
        self.assertTrue(all(rows[i + 1]["nu"] > rows[i]["nu"] for i in range(len(rows) - 1)))
        self.assertTrue(0.36830 < -rows[0]["nu"] < 0.40822)                 # EH.3's first-cell |nu| bracket
        self.assertTrue(0.02631 < -eh.survey_float([0.9925])[0]["nu"] < 0.05411)   # EH.3's cell [0.99, 0.995]
        # EH.5 below 4gamma/3: (3/rho^3)^n |nu|^3 D'_oo < L(8) on the certified window n = 3..8 at 0.9, and it fails for large n
        r9 = eh.survey_float([0.9])[0]
        L8 = eh._mods()[1].lower_float(0.9, 8, n=60)["L"]
        g = 3 / r9["rho"] ** 3
        self.assertGreater(g, 1)
        self.assertTrue(all(g**n * r9["T"] < L8 for n in range(3, 9)))
        self.assertGreater(g**12 * r9["T"], 0.7380)                          # beyond EE.4's e*(0.9) upper end: no window there


class CornerOnsetLevelFloatTests(unittest.TestCase):
    def test_theorem_ei_onset_level_floats(self):
        """Theorem EI (numpy only): EC.2's B_alpha and DZ.1's 3^k etabar_k in floats; EI.1's criterion Phi_N(k) with EF's float
        D'_oo, nu, 1-delta_N is increasing in k and first positive at the levels n1 the script certifies with arb (floats may only be
        smaller); below 4gamma/3 the onset grows as g = 3/rho^3 -> 1, and every n1 exceeds EH.4's window end."""
        import gasket_fractional_corner_onset_level as ei

        self.assertTrue(1937.0 < ei.B_float(0.8) < 1938.0)                  # EC.2: B_0.8 <= 1.94e3 (1.9375e3)
        self.assertTrue(1028.0 < ei.B_float(0.9) < 1029.0)                  # EC.2: B_0.9 <= 1.03e3
        self.assertGreater(ei.H_float(0.9, 1, 6), ei.H_float(0.9, 1, 7))   # H_k decreasing in k
        cert = {0.8: [13, 13, 13, 14, 18], 0.9: [159, 158, 159, 162, 191]}   # EI.2 (arb, --full; default: 0.9 one level later)
        prev = None
        for al in (0.8, 0.9):
            s = ei.onset_float(al)
            self.assertGreater(s["g"], 1.0)
            n1 = [s["n1"][N] for N in ei.NS]
            for a, b in zip(n1, cert[al]):
                self.assertLessEqual(a, b)
                self.assertGreaterEqual(a, b - 1)
            if prev is not None:
                self.assertTrue(all(a > b for a, b in zip(n1, prev)))
            prev = n1
        self.assertGreater(min(n1[:4]), 8)                                   # beyond EH.4's window end 8 at 0.9
        self.assertTrue(all(s["nas"][N] > 8 for N in (1, 2, 3, 6)))         # limit-substituted crossing after the window (OBSERVED)
        self.assertTrue(all(s["nas"][N] < s["n1"][N] for N in ei.NS))



class CornerTwoSidedRateFloatTests(unittest.TestCase):
    def test_theorem_ej_two_sided_rate_floats(self):
        """Theorem EJ (numpy only): EJ.1's every-level profile ceiling R^hi(x) = min(1/3, G x^(gamma-1), 1/V^lo) lies above the exact
        R_k(x) (affine recursion) for k = k0..k0+15; the float upper integrals U(14), kappa_hi(1, 14) sit just above EE's e*, kappa_1
        at 0.9, and EJ.2's criterion with them first holds at n = 33 (the level the script certifies with arb on --full)."""
        import numpy as np
        import gasket_fractional_corner_two_sided_rate as ej

        x = np.array([1e-3, 0.3, 1.0, 4.0, 20.0, 150.0, 3000.0])
        for k0 in (2, 6):
            R = ej.rhi_float(x, k0)[0]
            for k in range(k0, k0 + 16):
                self.assertTrue(np.all(ej.rk_float(x, k) <= R * (1 + 1e-12)))
        uf = ej.upper_float(0.9, 14, Ns=(1,), n=40)
        n, c = ej.crossing_float(0.9, uf["U"], uf["kappa"][1])
        self.assertTrue(c["e"] < uf["U"] < 1.03 * c["e"])
        self.assertTrue(c["kappa"][1] < uf["kappa"][1] < 1.03 * c["kappa"][1])
        self.assertEqual(n, 33)

class CornerExact0905FloatTests(unittest.TestCase):
    def test_theorem_ek_exact_0905_floats(self):
        """Theorem EK (numpy only): at alpha = 0.905 the float version of EJ.2's criterion with EJ.1's float upper integrals (k0 = 14)
        first holds at n = 68, 84, 104 for N = 1, 2, 3 -- the onset levels EK.1 certifies with arb on --full -- and the float U(14),
        kappa_hi(2), kappa_hi(3) lie above EK's certified lower bounds L(12) >= 0.73421, kappa_lo(2, 14) >= 0.618019,
        kappa_lo(3, 14) >= 1.70926 and U below EK's certified U(14) <= 0.740363."""
        import gasket_fractional_corner_exact_0905 as ek
        import gasket_fractional_corner_two_sided_rate as ej

        self.assertEqual(ek.A_S, "0.905")
        self.assertEqual(ek.EXPECT, {1: (67, 68), 2: (83, 84), 3: (102, 104)})
        uf = ej.upper_float(0.905, 14, n=40)
        self.assertTrue(0.73421 < uf["U"] < 0.740363)
        self.assertTrue(uf["kappa"][2] > 0.618019 and uf["kappa"][3] > 1.70926)
        for N in ej.NS:
            n, _ = ej.crossing_float(0.905, uf["U"], uf["kappa"][N], N=N)
            self.assertEqual(n, ek.EXPECT[N][1])
            self.assertTrue(ek.EJ_BRACKET[N][0] <= ek.EXPECT[N][0] <= ek.EJ_BRACKET[N][1])


class CornerExact0905N3FloatTests(unittest.TestCase):
    def test_theorem_el_exact_0905_n3_floats(self):
        """Theorem EL (numpy only): EL.1's left-node cell bound in floats -- on cells [a, a 5^(1/1600)] the exact R_k (affine recursion,
        k = 26..41) never exceeds EJ.1's ceiling R^hi(a) at the left node, and R_k is nonincreasing across the cell; EE's float limits
        e*, kappa_N put the first positive level at 68, 84, 103 for N = 1, 2, 3 at 0.905 (EL.2 certifies 103 with arb) and at 2586
        at 0.91 (EL.3 certifies every n >= 2587); EL's certified U(26) <= 0.739060, kappa_hi(3, 26) <= 1.722784 sit above the float
        limits and still give onset 103 in floats."""
        import numpy as np
        import gasket_fractional_corner_exact_0905_n3 as el
        import gasket_fractional_corner_two_sided_rate as ej

        self.assertEqual(el.EXPECT, {1: 68, 2: 84, 3: 103})
        self.assertEqual((el.EXPECT_091, el.EJ_091), (2587, (2564, 2616)))
        self.assertEqual(el.EK_LAST[3] + 1, el.EXPECT[3])          # with EK.1: one sign change 102 -> 103
        for t in (1.0, 2.5, 4.0, 5.0):
            a = 5.0**t
            x = a * 5.0 ** (np.linspace(0.0, 1.0, 6) / 1600)
            Ra = ej.rhi_float(np.array([a]), 26)[0][0]
            for k in range(26, 42):
                r = ej.rk_float(x, k)
                self.assertTrue(np.all(r <= Ra * (1 + 1e-12)))
                self.assertTrue(np.all(np.diff(r) <= 1e-15 * r[0]))
        ef, _ = ej._mods()
        c = ef.critical_floats(0.905, Ns=(1, 2, 3))
        for N in ej.NS:
            self.assertEqual(ej.crossing_float(0.905, c["e"], c["kappa"][N], N=N)[0], el.EXPECT[N])
        self.assertTrue(c["e"] < 0.739060 and c["kappa"][3] < 1.722784)
        self.assertEqual(ej.crossing_float(0.905, 0.739060, 1.722784, N=3)[0], 103)
        c91 = ef.critical_floats(0.91, Ns=(1,))
        n91 = ej.crossing_float(0.91, c91["e"], c91["kappa"][1], N=1)[0]
        self.assertTrue(el.EJ_091[0] < n91 < el.EXPECT_091)


class CornerExact091FloatTests(unittest.TestCase):
    def test_theorem_em_exact_091_floats(self):
        """Theorem EM (numpy only): EM.1's right-node lower cell bound in floats -- on cells [b 5^(-1/1600), b] the exact R_k (affine
        recursion, k = 14..29) never falls below EG.1's 1/V_14(b) at the right node, and R_k is nonincreasing across the cell; EE's
        float limits put the first positive level at 2586 at 0.91 and 15 at 0.89 (N = 1), as EM.2 / EM.3 certify with arb; EM's
        certified U(26) <= 0.73986384, kappa_hi(1, 26) <= 0.07466495 (0.91) and U(15) <= 0.737190, kappa_hi(1) <= 0.079005 (0.89)
        sit above the float limits and still give onsets 2586, 15 in floats."""
        import numpy as np
        import gasket_fractional_corner_exact_091 as em
        import gasket_fractional_corner_two_sided_rate as ej

        self.assertEqual((em.EXPECT91, em.EXPECT89), ((2585, 2586), (14, 15)))
        self.assertEqual((em.EJ4_LAST91, em.EL3_ONSET91), (2564, 2587))
        for t in (-3.0, 0.0, 2.5, 4.0, 5.0):
            b = 5.0**t
            x = b * 5.0 ** (-np.arange(5, -1, -1) / (5 * 1600))
            Rb = em.vlo_right_float(np.array([b]), 14)[0]
            for k in range(14, 30):
                r = ej.rk_float(x, k)
                self.assertTrue(np.all(r >= Rb * (1 - 1e-12)))
                self.assertTrue(np.all(np.diff(r) <= 1e-15 * r[0]))
        ef, _ = ej._mods()
        c91 = ef.critical_floats(0.91, Ns=(1,))
        self.assertEqual(ej.crossing_float(0.91, c91["e"], c91["kappa"][1], N=1)[0], em.EXPECT91[1])
        self.assertTrue(0.73971486 < c91["e"] < 0.73986384 and 0.07464970 < c91["kappa"][1] < 0.07466495)
        self.assertEqual(ej.crossing_float(0.91, 0.73986384, 0.07466495, N=1)[0], em.EXPECT91[1])
        c89 = ef.critical_floats(0.89, Ns=(1,))
        self.assertEqual(ej.crossing_float(0.89, c89["e"], c89["kappa"][1], N=1)[0], em.EXPECT89[1])
        self.assertTrue(c89["e"] < 0.737190 and c89["kappa"][1] < 0.079005)
        self.assertEqual(ej.crossing_float(0.89, 0.737190, 0.079005, N=1)[0], em.EXPECT89[1])


class CornerExact088FloatTests(unittest.TestCase):
    def test_theorem_en_exact_088_floats(self):
        """Theorem EN (numpy only): EN.1's two-sided D'_n in floats at alpha = 0.88, n = k0 = 9.  The scaled recursion w_j = u_j/s_j
        reproduces EJ's R_k where both are finite; the trapezoid D'_9 = int x^-a R_9 lies inside EN.1's bracket rebuilt from the
        certified D'_oo, Mt_oo, L(9), U(9) of EN.2 (and well below D'_oo); EJ.2 (b)'s braces bound at n = 9 recomputed from the certified
        endpoints is > 0 with D'_9 <= D'_oo (EM.4: undecided) and < 0 with EN.1's D_9^hi (EN.2: Y_9 < Y_oo); the float crossing is 10."""
        import numpy as np
        import gasket_fractional_corner_exact_088 as en
        import gasket_fractional_corner_two_sided_rate as ej

        self.assertEqual((en.EXPECT, en.ONSET, en.EJ4_WINDOW, en.K0), ((9, 10), 10, (2, 8), 9))
        x = 5.0 ** np.linspace(-6.0, 4.0, 41)
        for k in (1, 5, 9, 14):
            a, b = en.rk_scaled_float(x, k), ej.rk_float(x, k)
            self.assertTrue(np.all(np.abs(a - b) <= 1e-9 * np.abs(b)))
        al, n = 0.88, 9
        D = (5.4676986, 5.4679626)          # EN.2: D'_oo (rounded outward)
        M = (0.74287912, 0.74306202)        # EN.2: Mt_oo
        L, U = 0.73446007, 0.74222855       # EN.2: L(9) (lower), U(9) (upper)
        nu_hi, om = 0.4993144, (0.068040179, 0.06804675)
        klo = 0.08095188
        d9lo, d9hi = en.dn_bounds_float(D[0], D[1], M[0], M[1], L, U, al, n)
        self.assertTrue(abs(d9lo - 5.31126720) < 2e-8 and abs(d9hi - 5.31157011) < 2e-8)
        d9 = en.dprime_float(al, n)
        self.assertTrue(d9lo < d9 < d9hi < D[0])
        rho = 5**al / 3
        g = 3 / rho**3

        def braces(Dh):
            X = nu_hi**3 * g**n - L / Dh
            return (om[0] * X if X < 0 else om[1] / (1 - nu_hi * rho ** (-n)) * X) - 1.5 * klo / Dh

        self.assertGreater(braces(D[1]), 5e-4)     # EJ.2 (b) with D'_9 <= D'_oo: +6.965e-4, undecided
        self.assertLess(braces(d9hi), -2e-4)       # EN.1: -2.344e-4 < 0
        ef, _ = ej._mods()
        c = ef.critical_floats(al, Ns=(1,))
        self.assertTrue(L < c["e"] < U and klo < c["kappa"][1] < 0.08322902)
        self.assertEqual(ej.crossing_float(al, c["e"], c["kappa"][1], N=1)[0], en.EXPECT[1])


class CornerLevelOneFloatTests(unittest.TestCase):
    def test_theorem_eo_level_one_floats(self):
        """Theorem EO (numpy only): level 1 in closed form.  r_1 from the level-1 gasket Laplacian (6 vertices) equals AQ (1)'s
        (s + 5)/(s^2 + 7s + 9) and EJ's R_1; EO.1's closed forms of D'_1 and 1 - delta_1^(1) equal the trapezoid of x^-a R_1 and
        x^-a R_1 eta_1; Y_1 - Y_oo = rho^2 (om_1 - om) - om |nu| (rho + |nu|) recomputed from EN.2's / EO.2's certified om, |nu| endpoints
        (worst corner) is < 0 at 0.88 and 0.89; float signs of Y_n - Y_oo for n = 1..12 match the certified patterns."""
        import numpy as np
        import gasket_fractional_corner_level_one as eo
        import gasket_fractional_corner_two_sided_rate as ej

        E = [(0, 3), (3, 1), (1, 4), (4, 2), (2, 5), (5, 0), (3, 4), (4, 5), (5, 3)]
        L = np.zeros((6, 6))
        for i, j in E:
            L[i, i] += 1
            L[j, j] += 1
            L[i, j] -= 1
            L[j, i] -= 1
        v = np.array([1.0, -1.0, 0, 0, 0, 0])
        for s in (1e-3, 0.3, 1.0, 4.0, 50.0):
            r = 0.5 * v @ np.linalg.solve(L + s * np.eye(6), v)
            self.assertAlmostEqual(r, (s + 5) / (s * s + 7 * s + 9), places=13)
            self.assertAlmostEqual(r, (5 / 3) * float(ej.rk_float(np.array([5 * s]), 1)[0]), places=12)
        for al in (0.7, 0.8, 0.85, 0.88, 0.89, 0.9, 0.905, 0.91):
            rho = 5**al / 3
            D, om1 = eo.level_quad_float(al, 1)
            self.assertLess(abs(D - eo.j1_float(al) / rho), 1e-8)
            self.assertLess(abs(om1 - eo.om1_float(al)), 1e-10)
        # EO.2 recomputed from the certified endpoints (outward-rounded brackets; gap decreasing in om and |nu|)
        for al, om, nab, om1, ub in ((0.88, (0.068040179, 0.06804675), (0.49916739, 0.4993144), 0.0927170037, -1.703396e-02),
                                     (0.89, (0.070945361, 0.070951642), (0.46638151, 0.46651559), 0.0933602177, -1.793204e-02)):
            self.assertAlmostEqual(eo.om1_float(al), om1, places=9)
            worst = eo.level1_gap_float(al, nab[0], om[0])
            self.assertLess(abs(worst - ub), 1e-7)
            self.assertLess(worst, -0.017)
        ef, _ = ej._mods()
        for al, last in ((0.88, 9), (0.89, 14)):
            c = ef.critical_floats(al, Ns=(1,))
            vals = [eo.gap_n_float(al, n, -c["nu"], c["om"][1]) for n in range(1, 13)]
            self.assertEqual([n for n, x in enumerate(vals, 1) if x < 0], list(range(1, min(last, 12) + 1)))
            self.assertLess(abs(vals[0] - eo.level1_gap_float(al, -c["nu"], c["om"][1])), 1e-8)


class CornerExactLevelsFloatTests(unittest.TestCase):
    def test_theorem_ep_exact_levels_floats(self):
        """Theorem EP (numpy only): levels n = 1..6 at alpha = 0.85.  The level-n gasket Laplacian (n = 1..3; 6, 15, 42 vertices) gives
        the same r_n as AQ (1)'s recursion, and its eigen-expansion r_n = sum c_i/(s + lambda_i) (c_i = (v.phi_i)^2/2 >= 0) gives
        J_n = pi/sin(pi a) sum c_i lambda_i^-a = rho^n x trapezoid D'_n; the trapezoid 1 - delta_1^(n) equals EP.2's exact om_n
        (n = 1..6); Y_n - Y_oo = rho^(2n) (om_n - om) - om |nu| (rho^n + |nu|) recomputed at the worst corner of EP.2's certified
        om, |nu| brackets (widened by 1e-8) is < 0 for n = 1, 2, 3 and > 0 for n = 4, 5, 6."""
        import numpy as np
        import gasket_fractional_corner_exact_levels as ep
        import gasket_fractional_corner_level_one as eo

        self.assertEqual((ep.EXPECT85, ep.ONSET85, ep.SIGN85), ((3, 4), 5, {1: -1, 2: -1, 3: -1, 4: 1, 5: 1, 6: 1}))
        al = 0.85
        rho = 5**al / 3
        for n in (1, 2, 3):
            L, v = ep.gasket_laplacian(n)
            self.assertEqual(len(v), (3 ** (n + 1) + 3) // 2)
            for s in (1e-3, 0.3, 1.0, 4.0, 50.0):
                self.assertLess(abs(ep.r_graph(n, s) - ep.r_recursion(n, s)), 1e-12)
            lam, phi = np.linalg.eigh(L)
            c = 0.5 * (phi.T @ v) ** 2
            keep = lam > 1e-9
            self.assertLess(float(np.sum(c[~keep])), 1e-20)            # v is orthogonal to the constants
            J = np.pi / np.sin(np.pi * al) * float(np.sum(c[keep] * lam[keep] ** (-al)))
            D, _ = eo.level_quad_float(al, n)
            self.assertLess(abs(J / rho**n - D), 1e-8)
        om, nab = (0.059038919 - 1e-8, 0.059046046 + 1e-8), (0.59110183 - 1e-8, 0.59128836 + 1e-8)   # EP.2's brackets, widened
        for n, om_n in ep.OM_EXACT85.items():
            self.assertLess(abs(eo.level_quad_float(al, n)[1] - om_n), 1e-8)
            if ep.SIGN85[n] < 0:
                self.assertLess(ep.gap_float(al, n, nab[0], om[0], om_n), -1.5e-3)
            else:
                self.assertGreater(ep.gap_float(al, n, nab[1], om[1], om_n), 4e-4)


class CornerPoleStructureTests(unittest.TestCase):
    def test_theorem_eq_pole_structure(self):
        """Theorem EQ (numpy and pure-Python integers only): EQ.1's recursion A_(n+1) = [(s+6) A_n(p) - 2s(s+5) B_n(p)]/(s+2),
        B_(n+1) = (s+5) B_n(p) divides exactly and gives monic A_n, B_n of degrees 2^n, 2^n - 1 with A_n(0) = 3^(n+1), B_n(0) = 5^n,
        A_n(-6) = -3 B_n(-6) != 0, B_n = prod (p^k + 5) (n = 0..7); B_n/A_n equals the float AQ (1) recursion; the level-n gasket
        Laplacian (n = 1..4) has exactly 2^n distinct eigenvalues carrying v-weight, all > 0, and A_n changes sign (exact rationals) across each -mu -+ 1e-8."""
        import numpy as np
        import gasket_fractional_corner_exact_levels as ep
        import gasket_fractional_corner_pole_structure as eq

        for n in range(8):
            I = eq.eq1_identities(n)
            self.assertEqual((I["degA"], I["degB"], I["A0"], I["B0"], I["m6"]), (2**n, 2**n - 1, 3 ** (n + 1), 5**n, 0))
            self.assertTrue(I["monic"] and I["Bprod"] and I["B6pos"] and I["Am6"] != 0)
        for n in range(1, 5):
            A, B = eq.eq1_pair(n)
            for s in (1e-3, 0.3, 1.0, 4.0):
                self.assertLess(abs(eq.peval(B, s) / eq.peval(A, s) - ep.r_recursion(n, s)), 1e-12)
            nv, groups = eq.laplacian_weights(n)
            w = [g for g in groups if g[1] > 1e-12]
            self.assertEqual((nv, len(w)), ((3 ** (n + 1) + 3) // 2, 2**n))
            self.assertLess(max((g[1] for g in groups if g[1] <= 1e-12), default=0.0), 1e-20)
            self.assertGreater(min(g[0] for g in w), 1e-6)
            self.assertLess(abs(sum(g[1] for g in w) - 1.0), 1e-12)              # sum of residues = |v|^2/2 = 1
            from fractions import Fraction
            for mu, _ in w:                                                      # exact sign change of A_n across -mu -+ 1e-8
                lo, hi = Fraction(-float(mu) - 1e-8), Fraction(-float(mu) + 1e-8)
                self.assertLess(eq.peval(A, lo) * eq.peval(A, hi), 0)


class HResidueSignTests(unittest.TestCase):
    def test_theorem_er_h_residue_signs(self):
        """Theorem ER (pure-Python rationals and numpy only): at the level-n gasket Laplacian's v-weighted eigenvalues -mu (n = 1..4) the number
        of mu with q_(n-1)(-mu) = p^(n-1)(-mu) + 5 < 0 is 1 (n = 1) and 2^(n-2) (n >= 2), none with q = 0; p^m(-5) = 0 for m >= 1; and
        q_(n-1) has 2^(n-1) sign changes on exact rational probes (every interval of {p^(n-1) < -5} is bounded)."""
        from fractions import Fraction
        import gasket_fractional_corner_h_residue_signs as er
        import gasket_fractional_corner_pole_structure as eq

        v = -5
        for _ in range(6):
            v = v * (v + 5)
            self.assertEqual(v, 0)
        for n in range(1, 5):
            nv, groups = eq.laplacian_weights(n)
            w = [g for g in groups if g[1] > 1e-12]
            qc = er.q_poly(n)
            vals = [eq.peval(qc, Fraction(-float(mu))) for mu, _ in w]
            self.assertEqual((len(w), sum(1 for x in vals if x < 0), sum(1 for x in vals if x == 0)), (2**n, er.predicted_neg(n), 0))
            xs = [Fraction(-int(1000 * 6.3) + i, 1000) for i in range(0, 6300, 1)]
            sg = [eq.peval(qc, x) > 0 for x in xs]
            self.assertEqual(sum(1 for a, b in zip(sg, sg[1:]) if a != b), 2 ** (n - 1))



class HResidueSumTests(unittest.TestCase):
    def test_theorem_es_h_residue_sums(self):
        """Theorem ES (pure-Python integers and numpy only): the Laurent coefficients of h_n = Q_n/(2 A_n) at infinity (residue power sums)
        vanish for m < 2^(n-1) and equal 1/2 at m = 2^(n-1) (n = 1..8, exact); h_n(0) = 5^(n-1)/(2 3^(n+1)); at the level-n gasket
        Laplacian's v-weighted eigenvalues (n = 1..4, floats): sum h_j = 0, S^- = S^+, sum h_j/w_j = h_n(0), S^- >= (2/5) C^- (n >= 2),
        S_1^- = 1/(2 sqrt13)."""
        from fractions import Fraction
        import gasket_fractional_corner_h_residue_sums as es
        import gasket_fractional_corner_h_residue_signs as er
        import gasket_fractional_corner_pole_structure as eq

        for n in range(1, 9):
            half = 2 ** (n - 1)
            ps = es.power_sums_exact(n, half + 1)
            self.assertTrue(all(x == 0 for x in ps[:half]))
            self.assertEqual(ps[half], Fraction(1, 2))
            Q, A = es.q_pair(n)
            self.assertEqual(Fraction(eq.peval(Q, 0), 2 * eq.peval(A, 0)), Fraction(5 ** (n - 1), 2 * 3 ** (n + 1)))
        for n in range(1, 5):
            nv, groups = eq.laplacian_weights(n)
            w = [g for g in groups if g[1] > 1e-12]
            qc = er.q_poly(n)
            h = [c / (2 * float(eq.peval(qc, Fraction(-float(mu))))) for mu, c in w]
            c_neg = sum(c for (mu, c), hj in zip(w, h) if hj < 0)
            s_neg = -sum(x for x in h if x < 0)
            s_pos = sum(x for x in h if x > 0)
            self.assertLess(abs(sum(h)), 1e-9)
            self.assertLess(abs(s_neg - s_pos), 1e-9)
            self.assertLess(abs(sum(hj / mu for (mu, _), hj in zip(w, h)) - 5 ** (n - 1) / (2 * 3 ** (n + 1))), 1e-9)
            if n == 1:
                self.assertLess(abs(s_neg - 1 / (2 * 13**0.5)), 1e-9)
            else:
                self.assertGreaterEqual(s_neg, 0.4 * c_neg)


class HZeroLimitTests(unittest.TestCase):
    def test_theorem_et_h_zero_limit(self):
        """Theorem ET (pure Python and numpy only): the decimation recursion equals EQ.1's B_n/A_n and Q_n/(2A_n) exactly (n <= 5), the
        exact scaling 3^n 5^-n h_n(5^-n t) = R_n(t)/(2(5 + psi_(n-1)(t/5))); a float log-grid quadrature of ET.1's integral reproduces
        ES.4's H_n(0) (n = 1..6) and 3^n H_n(0) lies in ET.3's certified [L, U] = [0.19029, 1.93463]."""
        import numpy as np
        import gasket_fractional_corner_h_zero_limit as et

        et.FAILS.clear()
        for n in range(1, 6):
            et.exact_check(n)
        self.assertEqual(et.FAILS, [])
        for n in range(1, 7):
            u = np.linspace(np.log(1e-12), np.log(1e12 if n <= 3 else 1e6), 4001)  # float range; tails below 1e-10
            t = np.exp(u)
            f = np.array([3.0 ** n / 5.0 ** n * et.h_rec(n, float(x) / 5.0 ** n) for x in t]) * t
            val = float(np.sum((f[1:] + f[:-1]) * np.diff(u)) / 2)
            self.assertLess(abs(val / 3 ** n - float(et.ES_H0[n - 1])), 1e-6 / 3 ** n + 1e-9)
            self.assertTrue(0.19029 <= val <= 1.93463)


class HZeroValueTests(unittest.TestCase):
    def test_theorem_eu_h_zero_value(self):
        """Theorem EU (pure Python and numpy only): EU.1's closed form 2A_n = s B_n + (s+6) prod_(k<n)(p^k+3) as exact integer
        polynomials (n <= 6) and = AQ's recursion; EU.2's exact identities at rational points (n <= 4); a float log-grid quadrature of
        2*3^n H_n(0), E_n and D_n confirms 2*3^n H_n(0) = ln5 - E_n - D_n, 3^n H_n(0) <= ln5/2 and EU.3's bounds (n = 1..6)."""
        import math
        import numpy as np
        import gasket_fractional_corner_h_zero_value as eu

        eu.FAILS.clear()
        for n in range(0, 7):
            self.assertTrue(eu.poly_identity(n))
        for n in range(1, 5):
            eu.exact_checks(n)
        self.assertEqual(eu.FAILS, [])
        for n in range(1, 7):
            u = np.linspace(np.log(1e-12), np.log(1e12 if n <= 3 else 1e6), 4001)
            t = np.exp(u)
            fh, fe, fd = [], [], []
            for x in t:
                s = float(x) / 5.0 ** n
                R = (3.0 / 5.0) ** n * eu.r_closed(n, s)
                Rt = (3.0 / 5.0) ** n * eu.rt(n, s)
                q = eu.pn(n - 1, s) + 5
                fh.append(R / q * x)
                fe.append((s + 4) / (3 * (s + 2) * (s + 5)) * eu.g(n, s) * s)
                fd.append(x * R * Rt / (2 * q) * x)
            trap = lambda f: float(np.sum((np.array(f[1:]) + np.array(f[:-1])) * np.diff(u)) / 2)  # noqa: E731
            two_v, E, D3 = trap(fh), trap(fe), trap(fd)
            self.assertLess(abs(two_v - (math.log(5) - E - D3 / 3 ** n)), 1e-6)
            self.assertLess(abs(two_v / 2 / 3 ** n - float(eu.et.ES_H0[n - 1])), 1e-6 / 3 ** n + 1e-9)
            self.assertLessEqual(two_v / 2, math.log(5) / 2)
            if n >= 2:
                self.assertLessEqual(E, 5 ** (5 / 3 - n))


class HZeroRateConstantTests(unittest.TestCase):
    def test_theorem_ev_h_zero_rate_constant(self):
        """Theorem EV (pure Python and numpy only): EV.1's exact Taylor-coefficient bound 0 <= a_m <= 20^(1-m) for psi (m <= 40);
        psi(5v) = p(psi(v)) and EU.4's functional equation for R in floats; a float log-grid quadrature of
        c = (1/4) int t R^2/(5+psi(t/5)) lands inside EV.4's certified enclosure to 1e-7, and the enclosure contains EU's observed digits."""
        import math
        from fractions import Fraction
        import numpy as np
        import gasket_fractional_corner_h_zero_rate_constant as ev

        self.assertTrue(ev.coeff_bound_ok(40))
        self.assertEqual(ev.psi_coeffs(3)[2], Fraction(1, 20))
        for v in (0.01, 0.7, 3.0, 11.0):
            y = ev.psi_float(v)
            self.assertLess(abs(ev.psi_float(5 * v) - y * (y + 5)) / (1 + y * (y + 5)), 1e-9)
            t = 5 * v
            lhs = ev.R_float(t) * (3 + y)
            rhs = 0.6 * (5 + y) * ev.R_float(t / 5)
            self.assertLess(abs(lhs - rhs), 1e-12)
        lo, hi = Fraction(ev.C_LO), Fraction(ev.C_HI)
        self.assertLess(hi - lo, Fraction(1, 10 ** 27))
        self.assertLess(abs(Fraction(ev.C_OBS) - lo), Fraction(1, 10 ** 19))
        u = np.linspace(math.log(1e-8), math.log(5.0 ** 8), 3001)
        t = np.exp(u)
        f = np.array([x * x * ev.R_float(float(x)) ** 2 / (4 * (5 + ev.psi_float(float(x) / 5))) for x in t])
        c = float(np.sum((f[1:] + f[:-1]) * np.diff(u)) / 2)
        self.assertLess(abs(c - float(lo)), 1e-7)


class HZeroMellinTests(unittest.TestCase):
    def test_theorem_ew_mellin_zeros(self):
        """Theorem EW (pure Python only): EU.4's partition of unity sum_j F(5^j t) = 1 (F = tR/(5+psi(t/5))) holds in floats, so
        W(i omega_k) = int F t^(-i omega_k - 1) dt = 0 for omega_k = 2 pi k/ln5, k = 1, 2, 3 (log-grid trapezoid within 1e-9), while
        W(0) = ln5; psi(1) > 1 gives EW.1's decay (psi(5^m) >= psi(1)^(2^m) in floats, m <= 5)."""
        import math
        import gasket_fractional_corner_h_zero_mellin as ew
        import gasket_fractional_corner_h_zero_rate_constant as ev

        for t in (0.21, 0.5, 0.97):
            self.assertLess(ew.partition_defect(t), 1e-12)
        self.assertLess(abs(ew.mellin_float(0, n=3001).real - math.log(5)), 1e-9)
        for k in (1, 2, 3):
            self.assertLess(abs(ew.mellin_float(k, n=3001)), 1e-9)
        p1 = ev.psi_float(1.0)
        self.assertGreater(p1, 1.0)
        for m in range(1, 6):
            self.assertGreaterEqual(ev.psi_float(5.0 ** m), p1 ** (2 ** m) * (1 - 1e-9))


class HAlphaLimitTests(unittest.TestCase):
    def test_theorem_ex_alpha_limit(self):
        """Theorem EX (pure Python only): EX.1's exact integrand identity and dominator chain psi_k(t) >= (t/5^J)^(2^J) (rationals);
        float W(alpha) matches EX.3's certified values; W'(3/5) < 0 < W'(7/10); 2 rho^-n H_n(alpha) at n = 8 is within 0.2% of W(alpha)."""
        from fractions import Fraction
        import gasket_fractional_corner_h_alpha_limit as ex

        self.assertTrue(ex.dominator_ok(kmax=5))
        self.assertTrue(all(ex.identity_exact(n, a, Fraction(7)) for n in range(1, 5) for a in (-1, 0, 1)))
        certified = {-1.0: 71.79566867531049319, -0.5: 8.831549168255568108, 0.5: 0.5380024180337537157, 0.9: 0.8487179806251498868}
        for a, v in certified.items():
            self.assertLess(abs(ex.W_float(a, n=3001) - v), 1e-6 * max(1.0, v))
        self.assertLess(ex.W_float(0.6, n=3001, deriv=True), -0.27)
        self.assertGreater(ex.W_float(0.7, n=3001, deriv=True), 0.21)
        for a in (-0.5, 0.5):
            self.assertLess(abs(2 * ex.scaled_H_float(8, a, N=2001) / certified[a] - 1), 2e-3)


class HAlphaRateTests(unittest.TestCase):
    def test_theorem_ey_geometric_rate(self):
        """Theorem EY (pure Python): EY.1 log psi/psi_m <= (t/10)(2/5)^m; EY.2 |f_n/f - 1| <= (t/3)(2/5)^n on t <= (5/2)^n;
        EY.3 tail bound <= (2/5)^n for n >= 11 on a in [-1, 9/10]; EY.3 itself at alpha = 1/2, n = 11 against a coarse quadrature."""
        import gasket_fractional_corner_h_alpha_rate as ey

        self.assertTrue(ey.check_eps_lemma())
        self.assertLessEqual(ey.check_pointwise(ns=range(1, 6), pts=9), 1.0)
        self.assertTrue(ey.tail_ok(nmax=30))
        self.assertLess(ey.tail_bound(11, -1.0) / 0.4**11, 0.2)
        import math
        h = 0.05
        lo, hi = math.log(1e-12), math.log(2e8)
        N = int((hi - lo) / h) // 2 * 2
        h = (hi - lo) / N
        a = 0.5

        def I(F, a=a):
            s = 0.0
            for i in range(N + 1):
                t = math.exp(lo + i * h)
                s += (1 if i in (0, N) else (4 if i % 2 else 2)) * t ** (1 - a) * F(t)
            return 1e-12 ** (1 - a) / (30 * (1 - a)) + s * h / 3

        W = 2 * I(ey.f_inf)
        C = 2 * I(ey.f_inf, a - 1) / 6
        self.assertLess(abs(W - 0.5380024180337537), 1e-4)
        gap = abs(I(lambda t: ey.f_n(11, t)) - W / 2)
        self.assertLess(gap, (C + 1) * 0.4**11)


class HAlphaTailTests(unittest.TestCase):
    def test_theorem_ez_tail_all_n(self):
        """Theorem EZ (pure Python floats; arb certificates in the script): tail bound <= (2/5)^n for n >= 11, a in [-1, 9/10],
        monotone decreasing in a, and it fails at n = 10."""
        import gasket_fractional_corner_h_alpha_tail as ez

        self.assertGreater(ez.L_float(10), 2.0)
        for n in range(11, 60):
            prev = None
            for i in range(20):
                v = ez.L_float(n, -1 + 1.9 * i / 19)
                self.assertLess(v, -1.0)
                if prev is not None:
                    self.assertLess(v, prev)
                prev = v


class HAlphaConstantsTests(unittest.TestCase):
    def test_theorem_fa_ey_constants(self):
        """Theorem FA (pure Python; arb certificates in the script): sup d log g/d log y = 4 - sqrt15 > 0.127 (exact SOS identity and
        rational witness 39/10: KEPT FAILURE of EY's 0.127), tail constant e^(1/100)/30 <= 0.037, e^0.1 - 1 <= 0.106, EV.1 => psi(w) <= w e^(w/10)
        on (0, 10], and float W(-2) = 11291.83348548... so W(-2)/6 + 1 <= 1882.973."""
        from fractions import Fraction
        import math
        import gasket_fractional_corner_h_alpha_constants as fa
        import gasket_fractional_corner_h_alpha_limit as ex

        self.assertTrue(fa.sos_identity_ok())
        self.assertTrue(fa.witness_ok())
        self.assertGreater(fa.elasticity(Fraction(39, 10)), Fraction(127, 1000))
        self.assertTrue(fa.elasticity_grid_ok(n=500))
        self.assertTrue(fa.psi_bound_ok(npts=100))
        c = fa.float_constants()
        self.assertGreater(c["cstar"], 0.127)
        self.assertLess(c["cstar"], 0.12702)
        self.assertLess(c["tail"], 0.037)
        self.assertLess(c["logP"], 0.05)
        self.assertLess(c["exp_chord"], 0.106)
        w = ex.W_float(-2.0, n=2001)
        self.assertLess(abs(w - fa.W_M2_FLOAT), 1e-5)
        self.assertLess(w / 6 + 1, 1882.973)
        self.assertGreater(w, 71.8)  # W(-2) > W(-1) (EX.2 monotone side)
        self.assertTrue(math.isfinite(w))


class HAlphaSharpRateTests(unittest.TestCase):
    def test_theorem_fb_sharp_rate(self):
        """Theorem FB (pure Python floats; arb certificates in the script): FB.1's exact split f_n/f = e^Delta/(1+E) with
        (t/2)3^-n R <= E <= (t/6)3^-n(1+(3/5)^n) and 0 <= Delta <= Lam_n(t); sup_(n>=9) q^n beta_n < 0.24; tail tau_9 < 0.03 and
        tau_n tiny for n >= 11; the uniform constant C(n>=9) < 1331; V(0) equals EV's rate constant c."""
        import math
        import gasket_fractional_corner_h_alpha_sharp_rate as fb
        import gasket_fractional_corner_h_alpha_limit as ex

        for n in (2, 5, 9, 12):
            for k in range(9):
                t = 1e-3 * (3.0 ** n * 1e3) ** (k / 8)
                E, D, L, ratio, P = fb.split_float(n, t)
                self.assertAlmostEqual(ratio, math.exp(D) / (1 + E), delta=1e-10 * ratio)
                self.assertLessEqual(t / 2 * 3.0 ** -n / (3 * P), E * (1 + 1e-12))
                self.assertLessEqual(E, t / 6 * 3.0 ** -n * (1 + 0.6 ** n) * (1 + 1e-12))
                self.assertGreaterEqual(D, -1e-12)
                self.assertLessEqual(D, L)
        self.assertLess(max(fb.lam_bar_f(n) for n in range(9, 200)), 0.24)
        self.assertLess(math.exp(fb.best_J(9)[1]), 0.03)
        self.assertLess(max(fb.best_J(n)[1] for n in range(11, 30)), -40)
        self.assertTrue(all(fb.tail_log_analytic_ok(n) for n in range(30, 200)))
        cs, kap, gam, q = fb.fconst()
        chi = math.expm1(0.24) / 0.24
        W2, W52 = ex.W_float(-2.0, n=2001), ex.W_float(-2.5, n=2001)
        C9 = (1 + 0.6 ** 9) * W2 / 12 + 0.6 ** 9 * chi * fb.beta_f(9) * (W2 + W52) / 2 + 0.03
        self.assertLess(C9, 1331)
        self.assertLess(abs(fb.V_float(0.0, N=2000) - fb.EV_C), 1e-7)


class HAlphaBelowSmallNTests(unittest.TestCase):
    def test_theorem_fc_below_small_n(self):
        """Theorem FC (pure Python floats; arb certificates in the script): D_n = W/2 - rho^-n H_n > 0 for n = 2..10 at sample alphas in
        [-1, 1); KEPT FAILURE FC.3: D_1 < 0 near alpha = -1 (witness alpha = -4/5) and D_1 > 0 at -0.73; FC.2's small-t and tail constants."""
        import gasket_fractional_corner_h_alpha_below_small_n as fc

        self.assertTrue(all(fc.small_t_ok(n) for n in range(1, 11)))
        for n in (2, 10):
            for a in (-1.0, 0.5, 0.999):
                self.assertGreater(fc.D_float(n, a, N=1200), 0)
        self.assertLess(fc.D_float(1, -0.8, N=1200), 0)
        self.assertGreater(fc.D_float(1, -0.73, N=1200), 0)
        self.assertLess(fc.tail_fn_analytic(2, -1.0, 20), 1e-9)
        self.assertLess(fc.tail_fn_analytic(1, float(fc.N1_POS), 60), 1e-8)


class HAlphaN1CrossingTests(unittest.TestCase):
    def test_theorem_fd_n1_crossing_constants(self):
        """Theorem FD (arb certificates in the script): bracket and gap constants are consistent with FC.3; tail constants are small."""
        import gasket_fractional_corner_h_alpha_n1_crossing as fd
        import gasket_fractional_corner_h_alpha_below_small_n as fc

        self.assertLess(fd.A_LO, fd.A_HI)
        self.assertGreater(fd.A_LO, fc.N1_NEG)
        self.assertLess(fd.A_HI, fc.N1_POS)
        self.assertEqual((fd.G0, fd.G1), (fc.N1_NEG, fc.N1_POS))
        self.assertLess(fc.tail_fn_analytic(1, float(fd.A_HI), 60), 1e-8)


class HAlphaAnalyticTests(unittest.TestCase):
    def test_theorem_fe_dominator(self):
        """Theorem FE: the elementary bound |u|^k e^(-delta|u|) <= (k/(e delta))^k and the resulting dominator on FD.2's interval."""
        import gasket_fractional_corner_h_alpha_analytic as fe

        for k in (1, 2):
            self.assertTrue(fe.lemma_grid_ok(k, 0.05, umax=2000.0, N=20000))
        ts = [5.0 ** (m / 4) for m in range(-120, 121)]
        self.assertTrue(fe.dominator_ok(1, fe.G0, fe.G1, 0.05, ts))


class HAlphaMonotoneNTests(unittest.TestCase):
    def test_theorem_ff_monotone_n(self):
        """Theorem FF (pure Python floats; arb certificates in the script): G_(n+1) - G_n > 0 for n = 2, 10 at sample alphas in [-1, 1);
        KEPT FAILURE FF.2: G_2 < G_1 at alpha = -4/5 and G_2 > G_1 at -1/4; FB.1 small-t constants up to n + 1 = 11."""
        import gasket_fractional_corner_h_alpha_monotone_n as ff

        self.assertTrue(all(ff.fc.small_t_ok(n) for n in range(1, 12)))
        for n in (2, 10):
            for a in (-1.0, 0.5, 0.999):
                self.assertGreater(ff.dG_float(n, a, N=1200), 0)
        self.assertLess(ff.dG_float(1, float(ff.WITNESS), N=1200), 0)
        self.assertGreater(ff.dG_float(1, float(ff.N1_POS), N=1200), 0)
        self.assertLess(ff.N1_NEG, ff.N1_POS)


class HAlphaN1MonotoneCrossingTests(unittest.TestCase):
    def test_theorem_fg_n1_crossing(self):
        """Theorem FG (pure Python floats; arb certificates in the script): G_2 - G_1 changes sign once in (-0.5679, -0.5677),
        Delta' > 0 on [-13/20, -1/2], Delta > 0 on [-1/2, -3/8]; intervals abut FF.2's certified ranges."""
        import gasket_fractional_corner_h_alpha_n1_monotone_crossing as fg

        self.assertTrue(fg.D_LO == fg.ff.N1_NEG < fg.B_LO < fg.B_HI < fg.D_HI == fg.P_LO < fg.P_HI == fg.ff.N1_POS)
        self.assertTrue(all(fg.fc.small_t_ok(n) for n in (1, 2)))
        self.assertLess(fg.Delta_float(-0.58, N=1200)[0], 0)
        self.assertGreater(fg.Delta_float(-0.555, N=1200)[0], 0)
        for a in (-0.65, -0.5675, -0.5):
            self.assertGreater(fg.Delta_float(a, N=1200)[1], 1)
        for a in (-0.5, -0.4375, -0.375):
            self.assertGreater(fg.Delta_float(a, N=1200)[0], 0.1)


class HAlphaMonotoneLargeNTests(unittest.TestCase):
    def test_theorem_fh_large_n_monotone(self):
        """Theorem FH (pure Python floats; arb certificates in the script): pointwise L > U/3 with L <= V <= U, so the
        two-sided bounds L <= 3^n D_n (n >= 11) and 3^m D_m <= U (m >= 12) force G_(n+1) > G_n."""
        import gasket_fractional_corner_h_alpha_monotone_large_n as fh

        self.assertEqual(len(fh.PART), 41)
        self.assertEqual((fh.PART[0], fh.PART[-1]), (-1, 1))
        for a in (-1.0, 0.0, 0.9):
            L, U, V = fh.float_margin(a, N=600)
            self.assertLess(L, V)
            self.assertLess(V, U)
            self.assertGreater(L, U / 3)


class HAlphaSecondOrderTests(unittest.TestCase):
    def test_theorem_fi_second_order(self):
        """Theorem FI (pure Python floats; arb W values and mpmath observations in the script): the n-free dominator
        5^n Delta <= B, the pointwise limit 5^n Delta -> Q = -(t^2/20) f'/f + t/30, the exact IBP coefficient (2+3a)/60,
        and the closed form V2 = (2+3a) W(a-1)/120 by float quadrature."""
        from fractions import Fraction
        import gasket_fractional_corner_h_alpha_second_order as fi

        self.assertTrue(all(fi.V2_coef(Fraction(k, 3)) == (2 + Fraction(k, 1)) / 60 for k in range(-9, 3)))
        for n in (6, 9):
            for k in range(-20, 13):
                t = 5.0 ** (k / 2)
                if t <= 3.0 ** n:
                    self.assertLess(fi.delta5n_float(n, t), fi.B_float(t))
        for t in (0.1, 1.0, 10.0, 100.0):
            self.assertLess(abs(fi.delta5n_float(12, t) - fi.Q_float(t)), 1e-4 * fi.Q_float(t))
        for a in (-1.0, 0.0, 0.5):
            lhs, rhs = fi.ibp_float(a, N=800)
            self.assertLess(abs(lhs - rhs), 1e-5 * abs(rhs))
        self.assertAlmostEqual(fi.ibp_float(0.0, N=800)[1], 71.795668675310493 / 60, places=6)


class MeshMaxwellSignTests(unittest.TestCase):
    def test_theorem_fj_kappa_sign_every_level(self):
        """Theorem FJ: kappa_n(alpha) <= -4*0.243*(2/5)^n/R_n < 0 for n = 1..4 and alpha in (0,1) (floats), with
        theta_n >= 5^(1-n)(5-sqrt13)/2, the recursion equal to the spectral sum below -theta_n, and BA's digits."""
        import numpy as np
        import mesh_maxwell_sign as fj

        g3 = (5 - 3.605551275463989) / 2
        for n in (1, 2, 3):
            lam, w = fj.lambda_min(n)
            self.assertGreater(lam * 5**n, 5 * g3)
            C = fj.gasket(n)[1]
            va = np.zeros(len(w))
            va[C[0]], va[C[1]] = 1, -1
            ww, VV = np.linalg.eigh(fj.level_laplacian(n))
            cc = VV.T @ va
            theta = min(ww[k] for k in range(len(ww)) if abs(cc[k]) > 1e-9)
            self.assertGreater(theta * 5**n, 5 * g3)
            s = -0.9 * theta
            self.assertAlmostEqual(float(fj.rec_r(n, s)), 0.5 * float(np.sum(cc**2 / (ww + s))), places=7)
            for al in (0.1, 0.45, 0.9):
                d = fj.dense_level(n, al)
                R, sig, Y = d["R"], d["sig"], d["Y"]
                self.assertTrue(0 < Y <= 5.0**-n * R / 2)
                self.assertGreater(sig - 3 * Y, 0.243 * 5.0**-n * R)
                kap = 2**n * 4 / R**2 * (3 * Y - sig)
                self.assertLess(kap, -4 * 0.243 * 0.4**n / R)
        d = fj.dense_level(2, 0.45)
        self.assertAlmostEqual(4 * 4 / d["R"] ** 2 * (3 * d["Y"] - d["sig"]), -6.61391652027616, places=7)



class HAlphaRemainderRateTests(unittest.TestCase):
    def test_theorem_fk_remainder_rate(self):
        """Theorem FK (pure Python; arb W/V3 enclosures and mpmath observations in the script): FK.1's small-w ratio lemma as exact
        rational polynomial inequalities, EV.1's coefficient bound, FK.2's pointwise bound in floats where floats are accurate, and the
        float mirror of FK.3/FK.4's cell constants on [0,1/4] and [-3/4,-1/2] from the certified W values."""
        import math
        import gasket_fractional_corner_h_alpha_remainder_rate as fk

        self.assertTrue(fk.lemma_S_ok())
        self.assertTrue(fk.psi_coeff_ok(30))
        ok, worst = fk.float_fk2_check()
        self.assertTrue(ok)
        self.assertLess(worst, 1.0)
        # certified W upper ends (script output, arb 128 bits), keyed by argument
        W = {-2.0: 11291.83348549, -2.5: 199623.9636376, -3.0: 4254460.404973, -3.5: 106779495.2144, -4.0: 3096953650.650,
             -2.75: 901713.1828498, -3.25: 20909471.69750, -3.75: 565340184.9757, -4.25: 17521517568.02, -4.75: 613875307033.8}
        lam = fk.lam_bar_float(12)
        self.assertLess(lam, 0.04756)
        P3, P4 = fk.polys(12, lam, fk.float_consts())

        def integ(P, a0):
            s = 0.0
            for (k, j), c in P.items():
                s += c * (W[a0 - k] / 2 if j == 0 else (W[a0 - k] + W[a0 - k - j / 2]) / 2)
            return s

        C3 = 1.8 ** 12 * integ(P3, 0.0)
        C4 = 3.0 ** 12 * integ(P4, 0.0) / 12
        self.assertAlmostEqual(C3, 163.972, delta=0.01)
        self.assertAlmostEqual(C4, 274.125, delta=0.01)
        self.assertGreater(C3, W[-2.0] / 72)
        # FI.5's observed alpha = 0 gaps (minus V2) respect C3 (5/9)^n and match V3(0) (5/9)^n, V3(0) = -18.0315957988
        for n, obs in ((12, -0.01565), (20, -1.4e-4), (30, -4.0e-7), (40, -1.1e-9)):
            self.assertLess(abs(obs), C3 * (5 / 9) ** n)
            self.assertAlmostEqual(obs / (-18.0315957988 * (5 / 9) ** n), 1.0, delta=0.05)
        # alpha = -2/3: n_* = 13 from C4[-3/4,-1/2] and |V3(-2/3)| >= 606.8976
        C4m = 3.0 ** 12 * integ(P4, -0.75) / 12
        self.assertAlmostEqual(C4m, 27300.5, delta=1.0)
        self.assertGreater(606.8976, C4m * 13 * 0.6 ** 13)
        self.assertLess(606.8976, C4m * 12 * 0.6 ** 12)
        self.assertTrue(all((n + 1) * 0.6 ** (n + 1) < n * 0.6 ** n for n in range(13, 200)))
        self.assertLess(fk.lam_bar_float(13), lam)
        self.assertLess(math.log(2) / math.log(5), 0.5)


class HAlphaMonotoneNegativeTests(unittest.TestCase):
    def test_theorem_fl_monotone_negative_alpha(self):
        """Theorem FL (exact rationals + pure Python floats; arb certificates in the script): on [-3, -1], H_1 = +oo (alpha <= -1)
        and H_2 = +oo (alpha <= -2) from exact lower bounds of f_1, f_2; G_3 - G_2 and G_4 - G_3 change sign once inside the certified
        brackets (KEPT FAILURES FL.3/FL.4 with witnesses -5/2, -3/2); G_(n+1) > G_n for n = 4..11 at the ends of [-3, -1]."""
        import gasket_fractional_corner_h_alpha_monotone_negative as fl

        self.assertEqual(fl.fl1_checks(), {"f1_identity": True, "f1_lower": True, "f2_lower": True})
        self.assertTrue(fl.D3_LO < fl.B3_LO < fl.B3_HI < fl.D3_HI and fl.A_LO < fl.W3 < fl.D3_LO)
        self.assertTrue(fl.D2_LO < fl.B2_LO < fl.B2_HI < fl.D2_HI and -2 < fl.W2 < fl.D2_LO)
        self.assertTrue(all(fl.fc.small_t_ok(n) for n in range(1, 13)))
        self.assertAlmostEqual(fl.dG_float(2, float(fl.W2), N=1200)[0], -129.89, delta=0.01)
        self.assertAlmostEqual(fl.dG_float(3, float(fl.W3), N=1200)[0], -14712.35, delta=0.1)
        self.assertLess(fl.dG_float(2, float(fl.B2_LO), N=1200)[0], 0)
        self.assertGreater(fl.dG_float(2, float(fl.B2_HI), N=1200)[0], 0)
        self.assertLess(fl.dG_float(3, float(fl.B3_LO), N=1200)[0], 0)
        self.assertGreater(fl.dG_float(3, float(fl.B3_HI), N=1200)[0], 0)
        for n, a in ((2, -1.15), (3, -2.075)):
            self.assertGreater(fl.dG_float(n, a, N=1200)[1], 30)
        for n in (4, 11):
            for a in (-3.0, -2.0, -1.0):
                self.assertGreater(fl.dG_float(n, a, N=1200)[0], 0)


class DivergenceThresholdTests(unittest.TestCase):
    def test_theorem_fm_divergence_threshold(self):
        """Theorem FM (exact rationals): f_n ~ c t^-(2^(n-1)+1) with positive leading coefficient and an explicit lower bound
        f_n >= c_n t^-k_n for t >= T_n, n = 1..6, so H_n = +oo for alpha <= -2^(n-1); n = 1, 2 agree with FL.1."""
        import gasket_fractional_divergence_threshold as fm

        for n in range(1, 7):
            r = fm.certify(n)
            self.assertEqual(r["k"], 2 ** (n - 1) + 1)
            self.assertTrue(r["lead_pos"])
        self.assertEqual([fm.certify(n)["T"] for n in (1, 2, 3)], [64, 256, 2048])
        a, b = fm.float_check(2)
        self.assertAlmostEqual(a / b, 1.0, delta=1e-3)


class FinitenessWindowTests(unittest.TestCase):
    def test_theorem_fn_finiteness_window(self):
        """Theorem FN (exact rationals, Sturm): D_n has no root in [0, oo) and |f_n| <= C_n t^-k_n for t >= T_n, n = 1..4 in CI
        (n = 5, 6 in the script), so EX.1's finiteness half holds on (-2^(n-1), 1); negative control: Sturm finds the 2 roots of (t-1)(t-2)(t+1)."""
        import gasket_fractional_finiteness_window as fn
        from fractions import Fraction as Fr

        for n in range(1, 5):
            r = fn.certify(n)
            self.assertTrue(r["D0pos"])
            self.assertEqual(r["nroots"], 0)
            self.assertTrue(r["tail"])
        sq = fn.sturm([Fr(2), Fr(-1), Fr(-2), Fr(1)])
        self.assertEqual(fn.var([fn.sgn(q[0]) for q in sq]) - fn.var([fn.sgn(q[-1]) for q in sq]), 2)


class BelowMinus3CrossingTests(unittest.TestCase):
    def test_theorem_fo_below_minus3_crossing(self):
        """Theorem FO (KEPT FAILURE): G_5 - G_4 changes sign on (-7/2, -13/4); CI = pure-Python float Simpson sanity of the arb witnesses (script certifies)."""
        import gasket_fractional_below_minus3_crossing as fo

        for a in (-7.5, -4.0, -3.5):
            self.assertLess(fo.float_sign(a, N=2000), 0)
        for a in (-3.25, -3.0):
            self.assertGreater(fo.float_sign(a, N=2000), 0)
        self.assertAlmostEqual(fo.float_sign(-3.5, N=2000) / -706257.18807, 1.0, places=3)

class BelowMinus3UniqueTests(unittest.TestCase):
    def test_theorem_fp_beta4_unique(self):
        """Theorem FP: Delta_4' > 0 on [-7/2,-13/4] (script certifies with arb); CI = float central-difference sanity vs the certified cell lower bounds."""
        import gasket_fractional_below_minus3_crossing as fo

        h = 1e-3
        for a, lb in ((-3.5 + 2e-3, 7.58e6), (-3.4, 5.0e5), (-3.3, 9.0e4), (-3.26, 3.6e3)):
            d = (fo.float_sign(a + h, N=2000) - fo.float_sign(a - h, N=2000)) / (2 * h)
            self.assertGreater(d, lb * 0.5 if lb > 1e5 else lb)
        self.assertGreater(fo.float_sign(-3.25, N=2000), 0)
        self.assertLess(fo.float_sign(-3.5, N=2000), 0)



class BelowMinus3SignTests(unittest.TestCase):
    def test_theorem_fq_sign_between_witnesses(self):
        """Theorem FQ: Delta_4 > 0 on [-13/4,-3], < 0 on [-15/2,-7/2] (script certifies with arb); CI = float sanity on a grid."""
        import gasket_fractional_below_minus3_crossing as fo

        for a in (-3.25, -3.2, -3.15, -3.1, -3.05, -3.0):
            self.assertGreater(fo.float_sign(a, N=2000), 0)
        for a in (-7.0, -6.0, -5.0, -4.5, -4.0, -3.75, -3.6, -3.5):
            self.assertLess(fo.float_sign(a, N=2000), 0)


class BelowMinus3N5Tests(unittest.TestCase):
    def test_theorem_fr_n5_step_below_minus3(self):
        """Theorem FR: Delta_5 = G_6 - G_5 < 0 on [-15/2,-41/8], > 0 on [-81/16,-3], Delta_5' > 0 on [-41/8,-81/16] (script certifies with arb);
        CI = pure-Python float Simpson sanity (overflow-safe product form of f_n) on a grid, plus mpmath-independent spot values."""
        import gasket_fractional_below_minus3_n5 as fr

        for a in (-7.5, -7.0, -6.5, -6.0, -5.5, -5.25, -5.125):
            self.assertLess(fr.float_delta(a), 0)
        for a in (-5.0625, -5.0, -4.5, -4.0, -3.5, -3.25, -3.0):
            self.assertGreater(fr.float_delta(a), 0)
        for a in (-5.125, -5.1, -5.0625):
            self.assertGreater(fr.float_delta(a, d=1), 0)
        self.assertAlmostEqual(fr.float_delta(-5.0) / 8182776366.69, 1.0, places=6)
        self.assertAlmostEqual(fr.float_delta(-3.0) / 80701.9121543, 1.0, places=6)
        # float f_n agrees with FL's exact rational f_n
        import gasket_fractional_corner_h_alpha_monotone_negative as fl
        from fractions import Fraction as Fr
        for n in (5, 6):
            num, den = fl.f_rational(n)
            for t in (Fr(1, 7), Fr(3), Fr(1000), Fr(10 ** 6)):
                ex = float(fl._peval(num, t) / fl._peval(den, t))
                self.assertAlmostEqual(fr.f_float(n, float(t)) / ex, 1.0, places=10)


class GeneralTailN6Tests(unittest.TestCase):
    def test_theorem_fs_general_tail_and_n6_step(self):
        """Theorem FS: FS.1 exact coefficient checks for n <= 6 (script does n <= 8); Delta_6 = G_7 - G_6 < 0 on [-15/2,-59/8], Delta_6' > 0 on [-59/8,-29/4],
        > 0 on [-29/4,-3] (script certifies with arb); CI = float Simpson sanity on a grid plus the FS.1 hand bounds at sample points."""
        import gasket_fractional_below_minus3_n5 as fr
        import gasket_fractional_below_minus3_n6 as fs

        for n in range(1, 7):
            self.assertTrue(all(fs.fs1_check(n).values()))
        for n in (6, 7):
            for t in (0.5, 10.0, 1e3, 1e5, 1e6):
                f = fr.f_float(n, t)
                self.assertTrue(0 < f <= 1 / 30)
                import math
                logC = n * math.log(3) + n * 2 ** (n - 1) * math.log(5)
                self.assertLessEqual(math.log(f), logC - (2 ** (n - 1) + 1) * math.log(t) + 1e-9)
        for a in (-7.5, -7.45, -7.4, -7.375):
            self.assertLess(fr.float_delta(a, n=6), 0)
        for a in (-7.25, -7.0, -6.0, -5.0, -4.0, -3.5, -3.0):
            self.assertGreater(fr.float_delta(a, n=6), 0)
        for a in (-7.375, -7.35, -7.3, -7.25):
            self.assertGreater(fr.float_delta(a, n=6, d=1), 0)
        self.assertAlmostEqual(fr.float_delta(-3.0, n=6) / 37453.9459, 1.0, places=6)
        self.assertAlmostEqual(fr.float_delta(-7.5, n=6) / -1.781097439e18, 1.0, places=6)


class BelowMinus3N7Tests(unittest.TestCase):
    def test_theorem_ft_n7_step_positive(self):
        """Theorem FT: Delta_7 = G_8 - G_7 > 0 on [-15/2,-3] (script certifies with arb, cells of width <= 1/2); CI = float Simpson sanity on a grid
        plus agreement with the certified-consistent values at -3 and -15/2."""
        import gasket_fractional_below_minus3_n5 as fr
        import gasket_fractional_below_minus3_n7 as ft

        self.assertTrue(all(ft.fs1_check(7).values()))
        for a in (-7.5, -7.25, -7.0, -6.5, -6.0, -5.0, -4.0, -3.5, -3.0):
            self.assertGreater(fr.float_delta(a, n=7), 0)
        self.assertAlmostEqual(fr.float_delta(-3.0, n=7) / 14298.5446, 1.0, places=6)
        self.assertAlmostEqual(fr.float_delta(-7.5, n=7) / 5.93667138e18, 1.0, places=6)


class PoleSideFailureTests(unittest.TestCase):
    def test_theorem_fu_pole_side_failure_every_n(self):
        """Theorem FU: FU.1 exact coefficient checks for n <= 4 (script does n <= 7), the rational constants and eps_n >= 1/(60+3n), the hand bounds on
        float f_n at sample points for n = 4, 5, 6, and float Simpson signs of Delta_n just right of the pole (script certifies FU.3 with arb)."""
        import math
        import gasket_fractional_below_minus3_n5 as fr
        import gasket_fractional_pole_side_failure as fu

        for n in range(1, 5):
            self.assertTrue(all(fu.exact_checks(n).values()))
        self.assertTrue(fu.constant_checks())
        for n in range(1, 41):
            self.assertGreaterEqual(fu.eps(n), fu.Fr(1, 60 + 3 * n))
            self.assertLess(fu.eps(n), 1)
        self.assertAlmostEqual(float(fu.eps(4)), 0.0184522, places=6)
        for n in (4, 5, 6):
            K = 2 ** (n - 1)
            for t in (1.0 * fu.T(n), 2.0 * fu.T(n), 5.0 * fu.T(n)):
                lf = math.log(fr.f_float(n, t))
                self.assertGreaterEqual(lf, math.log(100 / 429) + n * math.log(3) + n * K * math.log(5) - (K + 1) * math.log(t) - 1e-9)
            m = n + 1
            for t in (0.3, 7.0, 5.0 ** n, 30 * 5.0 ** n, 1e4 * 5.0 ** n):
                w = t / 5 ** n
                bound = math.log(3 ** m / t) - max(math.log(5), K * math.log(w), 2 * K * math.log(w / 5))
                f = fr.f_float(m, t)
                self.assertTrue(0 <= f <= 1 / 30)
                if f > 0:
                    self.assertLessEqual(math.log(f), bound + 1e-9)
        for n, a, hi in ((4, -7.95, 1e30), (4, -7.6, 1e30), (5, -15.9, 1e17), (5, -12.0, 1e17), (5, -8.0, 1e17)):
            self.assertLess(fr.float_delta(a, n=n, hi=hi, N=3000), 0)


class N7WindowTests(unittest.TestCase):
    def test_theorem_fw_n7_window(self):
        """Theorem FW: Delta_7 = G_8 - G_7 < 0 on [-64+eps_7,-41/4], Delta_7' > 0 on [-41/4,-81/8], > 0 on [-81/8,-15/2] (script certifies with arb);
        CI = exact gap-free rational partitions joining FU.1 and FT.1, plus float Simpson signs, values and the float location of beta_7 (OBSERVED)."""
        import gasket_fractional_below_minus3_n5 as fr
        import gasket_fractional_n7_window as fw

        self.assertTrue(fw.joins())
        self.assertEqual(fw.END, fw.Fr(-15, 2))
        self.assertTrue(fw.LO < fw.A < fw.B < fw.END)
        self.assertAlmostEqual(float(fw.LO), -64 + 0.0168318, places=6)
        for a in fw.FLOAT_NEG:
            self.assertLess(fr.float_delta(a, n=7), 0)
        for a in fw.FLOAT_POS:
            self.assertGreater(fr.float_delta(a, n=7), 0)
        for a in fw.FLOAT_SLOPE:
            self.assertGreater(fr.float_delta(a, n=7, d=1), 0)
        self.assertAlmostEqual(fr.float_delta(-10.25, n=7) / -3.95704182e27, 1.0, places=6)
        self.assertAlmostEqual(fr.float_delta(-10.125, n=7) / 1.41175050e27, 1.0, places=6)
        b = fw.float_beta()
        self.assertTrue(float(fw.A) < b < float(fw.B))
        self.assertAlmostEqual(b, -10.1907109, places=5)


if __name__ == "__main__":
    unittest.main()
