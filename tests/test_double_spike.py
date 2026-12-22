"""cd-isotope 的行为测试：正向模型 → 反演 → 精确恢复。"""
from __future__ import annotations

import unittest

from cd_isotope import (
    NATURAL_CD, SPIKE_111_113, delta, forward, fractionate, invert, mix,
    monte_carlo, normalise, ratios,
)


class LawTest(unittest.TestCase):
    def test_normalise_sums_to_one(self):
        c = normalise({106: 2.0, 110: 6.0})
        self.assertAlmostEqual(sum(c.values()), 1.0)
        self.assertAlmostEqual(c[106], 0.25)

    def test_fractionate_round_trip(self):
        c = fractionate(NATURAL_CD, 1.3, 110)
        back = fractionate(c, -1.3, 110)
        for i in NATURAL_CD:
            self.assertAlmostEqual(back[i], NATURAL_CD[i], places=12)

    def test_unknown_reference(self):
        with self.assertRaises(KeyError):
            ratios(NATURAL_CD, 999)


class MixTest(unittest.TestCase):
    def test_midpoint_is_average(self):
        m = mix(NATURAL_CD, SPIKE_111_113, 0.5)
        for i, v in m.items():
            self.assertAlmostEqual(v, (NATURAL_CD[i] + SPIKE_111_113[i]) / 2)

    def test_invalid_p(self):
        for p in (0.0, 1.0, -0.1, 1.1):
            with self.assertRaises(ValueError):
                mix(NATURAL_CD, SPIKE_111_113, p)


class ForwardTest(unittest.TestCase):
    def test_ratio_keys(self):
        r = forward(gamma=0.0, beta=0.0)
        self.assertEqual(set(r), set(NATURAL_CD) - {110})


class InvertTest(unittest.TestCase):
    def check(self, p: float, beta: float, gamma: float) -> None:
        meas = forward(p=p, beta=beta, gamma=gamma)
        sol = invert(meas)
        self.assertAlmostEqual(sol.p, p, places=6)
        self.assertAlmostEqual(sol.beta, beta, places=6)
        self.assertAlmostEqual(sol.gamma, gamma, places=6)
        self.assertLess(sol.rms, 1e-9)

    def test_recover_single(self):
        self.check(0.4, 1.2, -0.8)

    def test_recover_grid(self):
        for p in (0.2, 0.5, 0.8):
            for beta in (-2.0, 0.0, 1.5):
                for gamma in (-1.0, 0.0, 0.5):
                    with self.subTest(p=p, beta=beta, gamma=gamma):
                        self.check(p, beta, gamma)

    def test_needs_three_isotopes(self):
        with self.assertRaises(ValueError):
            invert({112: 1.0, 114: 2.0})

    def test_rejects_nonpositive_ratio(self):
        meas = forward(p=0.5, beta=1.0, gamma=0.3)
        meas[112] = 0.0
        with self.assertRaises(ValueError):
            invert(meas)

    def test_bad_arguments(self):
        meas = forward(p=0.5, beta=1.0, gamma=0.3)
        with self.assertRaises(ValueError):
            invert(meas, x0=(1.2, 0.0, 0.0))
        with self.assertRaises(ValueError):
            invert(meas, isotopes=[111, 112, 113, 999])
        with self.assertRaises(KeyError):
            delta(0.0, 999)


class DeltaTest(unittest.TestCase):
    def test_zero(self):
        self.assertEqual(delta(0.0, 114), 0.0)

    def test_matches_ratio_of_fractionated(self):
        gamma = 0.7
        f = fractionate(NATURAL_CD, gamma, 110)
        expected = ((f[114] / f[110]) / (NATURAL_CD[114] / NATURAL_CD[110]) - 1) * 1000
        self.assertAlmostEqual(delta(gamma, 114), expected, places=10)

    def test_scale(self):
        self.assertAlmostEqual(delta(0.5, 112, per_mil=False),
                               delta(0.5, 112) / 1000)


class MonteCarloTest(unittest.TestCase):
    def test_zero_sigma_exact(self):
        meas = forward(p=0.5, beta=1.0, gamma=0.3)
        out = monte_carlo(meas, {i: 0.0 for i in meas}, n=5)
        self.assertAlmostEqual(out["gamma_p50"], 0.3, places=6)

    def test_seeded_reproducible_and_spread(self):
        meas = forward(p=0.5, beta=1.0, gamma=0.3)
        sigma = {i: 0.001 for i in meas}
        a = monte_carlo(meas, sigma, n=20, seed=42)
        b = monte_carlo(meas, sigma, n=20, seed=42)
        self.assertEqual(a, b)
        self.assertGreater(a["gamma_p84"] - a["gamma_p16"], 0.0)

    def test_bad_arguments(self):
        meas = forward(p=0.5, beta=1.0, gamma=0.3)
        with self.assertRaises(ValueError):
            monte_carlo(meas, {}, n=0)
        with self.assertRaises(ValueError):
            monte_carlo(meas, {112: -0.1}, n=5)


if __name__ == "__main__":
    unittest.main()
