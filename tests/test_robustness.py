"""Worst-case energy-error bounds and correlated energy sampling."""
import contextlib
import csv
from io import StringIO
import itertools
import json
import math
from pathlib import Path
import random
from statistics import NormalDist
import tempfile
import unittest

from conformerlens.__main__ import main
from conformerlens.core import (Conformer, R, critical_energy_error, evaluate, extreme_means, sample_energies)

T = 298.15
PAIR = [Conformer("A", 0, 1.5), Conformer("B", .3, 4.5)]
EX = Path(__file__).resolve().parents[1] / "examples"


def brute_force(rows, eps):
    means = []
    for signs in itertools.product((-1, 1), repeat=len(rows)):
        moved = [Conformer(r.key, r.energy + s * eps, r.value, r.degeneracy) for r, s in zip(rows, signs, strict=True)]
        means.append(evaluate(moved, T)["mean"])
    return min(means), max(means)


class WorstCaseTests(unittest.TestCase):
    def test_threshold_scan_equals_brute_force(self):
        rng = random.Random(7)
        for _ in range(120):
            n = rng.randint(2, 6)
            rows = [Conformer(f"c{i}", rng.uniform(0, 3), rng.uniform(-2, 8), rng.choice((1, 1, 2, 3)))
                    for i in range(n)]
            eps = rng.choice((0.0, 0.05, 0.4, 1.5, 6.0))
            for got, want in zip(extreme_means(rows, T, eps), brute_force(rows, eps), strict=True):
                self.assertAlmostEqual(got, want, places=10)

    def test_two_state_closed_form(self):
        low, high = extreme_means(PAIR, T, 0.1)
        b = lambda gap: 1 / (1 + math.exp(gap / (R * T)))  # noqa: E731
        self.assertAlmostEqual(high, 1.5 + 3 * b(0.3 - 0.2), places=12)
        self.assertAlmostEqual(low, 1.5 + 3 * b(0.3 + 0.2), places=12)
        for value in extreme_means(PAIR, T, 0.0):
            self.assertAlmostEqual(value, evaluate(PAIR, T)["mean"], places=12)

    def test_critical_error_reaches_the_tolerance_exactly(self):
        base = evaluate(PAIR, T)["mean"]
        for tol in (0.05, 0.25, 1.0):
            res = critical_energy_error(PAIR, T, tol)
            eps = res["critical_energy_error_kcal"]
            low, high = extreme_means(PAIR, T, eps)
            self.assertAlmostEqual(max(high - base, base - low), tol, places=8)
            low, high = extreme_means(PAIR, T, eps * 0.99)
            self.assertLess(max(high - base, base - low), tol)
            self.assertAlmostEqual(res["first_order_estimate_kcal"], eps, delta=0.2 * eps + 0.02)

    def test_out_of_reach_and_flat_property(self):
        res = critical_energy_error(PAIR, T, 3.0)  # beyond max(4.5 - mean, mean - 1.5)
        self.assertIsNone(res["critical_energy_error_kcal"])
        flat = [Conformer("A", 0, 2.0), Conformer("B", 0.5, 2.0)]
        res = critical_energy_error(flat, T, 0.1)
        self.assertIsNone(res["critical_energy_error_kcal"])
        self.assertIsNone(res["first_order_estimate_kcal"])
        with self.assertRaises(ValueError):
            critical_energy_error(PAIR, T, -1)

    def test_conformers_far_above_the_minimum_keep_their_weight(self):
        # a conformer 25 kcal/mol up has a relative weight near 1e-18; the scan must not drop it
        rows = [Conformer("a", 0, 0.0), Conformer("b", 3, 1.0), Conformer("c", 25, 10.0)]
        for eps in (8.0, 12.0, 16.0):
            for got, want in zip(extreme_means(rows, T, eps), brute_force(rows, eps), strict=True):
                self.assertAlmostEqual(got, want, places=10)

    def test_tolerance_within_rounding_of_the_largest_shift(self):
        rows = [Conformer("a", 0, 1.1), Conformer("b", 0.5, 3.3), Conformer("c", 1.0, 0.7)]
        mean = evaluate(rows, T)["mean"]
        reach = max(3.3 - mean, mean - 0.7)
        res = critical_energy_error(rows, T, math.nextafter(reach, 0))  # must not raise
        self.assertTrue(res["critical_energy_error_kcal"] is None or res["critical_energy_error_kcal"] > 0)


class SamplingTests(unittest.TestCase):
    def test_no_noise_means_no_sampling(self):
        self.assertIsNone(sample_energies(PAIR, T, 0, 0, 1000, 1))
        for bad in ((-0.1, 0), (0, float("nan"))):
            with self.assertRaises(ValueError):
                sample_energies(PAIR, T, *bad, 1000, 1)

    def test_independent_noise_against_the_normal_cdf(self):
        res = sample_energies(PAIR, T, 0.3, 0.0, 100000, 2026)
        expected = NormalDist().cdf(-0.3 / (0.3 * math.sqrt(2)))  # gap noise has SD sigma * sqrt(2)
        self.assertAlmostEqual(res["prob_lowest"]["B"], expected, delta=0.006)
        self.assertAlmostEqual(sum(res["prob_lowest"].values()), 1.0, places=12)
        self.assertAlmostEqual(res["prob_minimum_changes"], res["prob_lowest"]["B"], places=12)
        self.assertEqual(res, sample_energies(PAIR, T, 0.3, 0.0, 100000, 2026))

    def test_shared_scale_acts_on_gaps_only(self):
        tied = [Conformer("A", 0, 1.0), Conformer("B", 0, 3.0)]
        res = sample_energies(tied, T, 0.0, 0.5, 500, 3)
        self.assertAlmostEqual(res["q05"], 2.0, places=12)
        self.assertAlmostEqual(res["q95"], 2.0, places=12)
        res = sample_energies(PAIR, T, 0.0, 0.3, 4000, 3)
        self.assertEqual(res["prob_lowest"]["B"], 0.0)  # scaling never reorders the conformers
        self.assertLess(res["q05"], evaluate(PAIR, T)["mean"])
        self.assertGreater(res["q95"], evaluate(PAIR, T)["mean"])

    def test_tolerance_probability(self):
        res = sample_energies(PAIR, T, 0.3, 0.0, 20000, 5, tolerance=0.0)
        self.assertGreater(res["prob_exceeds_tolerance"], 0.99)
        res = sample_energies(PAIR, T, 0.3, 0.0, 20000, 5, tolerance=10.0)
        self.assertEqual(res["prob_exceeds_tolerance"], 0.0)


class CliTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def cli(self, *args):
        with contextlib.redirect_stdout(StringIO()), contextlib.redirect_stderr(StringIO()):
            return main(list(map(str, args)))

    def test_single_group_outputs(self):
        out = self.root / "r"
        self.assertEqual(self.cli(EX / "cnbpct_dlpno.csv", "--electronic", "--tolerance", "0.5", "--energy-sd", "0.5",
                                  "--gap-scale-sd", "0.2", "--draws", "2000", "-o", out), 0)
        record = json.loads((out / "scenario.json").read_text(encoding="utf-8"))
        budget, noise = record["error_budget"], record["energy_uncertainty"]
        self.assertLess(budget["critical_energy_error_kcal"], 0.1)  # CNBPCT is very fragile
        self.assertEqual(budget["direction"], "up")
        self.assertEqual(noise["draws"], 2000)
        self.assertAlmostEqual(sum(noise["prob_lowest"].values()), 1.0, places=12)
        with (out / "conformer_weights.csv").open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        self.assertAlmostEqual(sum(float(r["scenario_prob_lowest_under_energy_noise"]) for r in rows), 1.0, places=9)

    def test_defaults_leave_the_new_fields_empty(self):
        out = self.root / "plain"
        self.assertEqual(self.cli(EX / "two_state.csv", "-o", out), 0)
        record = json.loads((out / "scenario.json").read_text(encoding="utf-8"))
        self.assertIsNone(record["error_budget"])
        self.assertIsNone(record["energy_uncertainty"])

    def test_screen_reports_the_critical_error(self):
        out = self.root / "s"
        self.assertEqual(self.cli(EX / "screen_demo.csv", "--electronic", "--screen", "--tolerance", "0.5", "-o", out), 0)
        groups = json.loads((out / "screen.json").read_text(encoding="utf-8"))["groups"]
        for g in groups:
            crit = g["critical_energy_error_kcal"]
            self.assertTrue(crit is None or crit > 0)
        self.assertIn("Energy error to move mean by 0.5", (out / "screen.html").read_text(encoding="utf-8"))

    def test_rejections(self):
        for args in (["--energy-sd", "-1"], ["--gap-scale-sd", "nan"], ["--tolerance", "-0.1"],
                     ["--energy-sd", "0.3", "--draws", "10"]):
            with self.subTest(args=args):
                self.assertEqual(self.cli(EX / "two_state.csv", *args, "-o", self.root / "bad"), 2)
                self.assertFalse((self.root / "bad").exists())


if __name__ == "__main__":
    unittest.main()
