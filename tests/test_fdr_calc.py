#!/usr/bin/env python3
"""Test-suite for clinical-multiple-testing-fdr-cli.

Run from the repository root:

    python3 -m unittest discover -s tests -v

Sections
--------
* normal-distribution primitives
* the seven FWER/FDR methods against a checked-in R 4.6.1 reference
* group-sequential boundaries against the classical O'Brien-Fleming table
* SVG well-formedness and byte determinism
* CLI end-to-end runs
* jikeyan.cn URL existence and repository compliance scan
"""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
import xml.dom.minidom
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from fdr_calc import __version__  # noqa: E402
from fdr_calc.adjust import (  # noqa: E402
    METHODS,
    adjust_one,
    benjamini_hochberg,
    bonferroni,
    hochberg,
    holm,
    hommel,
    sidak,
    storey_pi0,
    storey_qvalues,
)
from fdr_calc.group_sequential import (  # noqa: E402
    crossing_probability,
    solve_boundaries,
    spending,
)
from fdr_calc.stats_math import (  # noqa: E402
    norm_cdf,
    norm_ppf,
    norm_sf,
    two_sided_p,
    z_from_two_sided_p,
)
from fdr_calc.svg_plots import alpha_spending_svg, fdr_comparison_svg  # noqa: E402

DATA = ROOT / "data" / "biomarker_pvalues_synthetic.csv"
R_REFERENCE = ROOT / "tests" / "r_reference_fdr.json"
SITEMAP_DIR = Path(
    os.environ.get(
        "JIKEYAN_SITEMAP_DIR", "/Users/rex/code/astro_junshian/site-icon18/dist/jikeyan"
    )
)


def read_demo() -> tuple[list[str], list[float]]:
    labels, values = [], []
    with DATA.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            labels.append(row["test_id"])
            values.append(float(row["p_value"]))
    return labels, values


# ---------------------------------------------------------------------------
# Normal distribution
# ---------------------------------------------------------------------------
class TestStatsMath(unittest.TestCase):
    def test_quantiles_match_reference_values(self) -> None:
        cases = {
            0.5: 0.0,
            0.975: 1.959963984540054,
            0.025: -1.959963984540054,
            0.9: 1.2815515655446004,
            0.001: -3.090232306167813,
            1e-10: -6.361340902404056,
            0.9875: 2.2414027276049463,
        }
        for p, expected in cases.items():
            self.assertAlmostEqual(norm_ppf(p), expected, places=13, msg=f"p={p}")

    def test_quantile_inverts_cdf(self) -> None:
        for p in (1e-8, 1e-4, 0.01, 0.2, 0.5, 0.8, 0.95, 0.999):
            z = norm_ppf(p)
            self.assertAlmostEqual(norm_cdf(z), p, places=15, msg=f"p={p}")

    def test_tail_is_symmetric_and_exact(self) -> None:
        self.assertEqual(norm_sf(0.0), 0.5)
        self.assertAlmostEqual(norm_sf(1.0) + norm_cdf(1.0), 1.0, places=16)
        # 2 * P(Z > 1.959963984540054) == 0.05 to within one ulp
        self.assertAlmostEqual(two_sided_p(1.959963984540054), 0.05, places=15)

    def test_two_sided_round_trip(self) -> None:
        for z in (0.5, 1.96, 2.5, 3.3, 4.33):
            self.assertAlmostEqual(z_from_two_sided_p(two_sided_p(z)), z, places=12)

    def test_quantile_rejects_bad_input(self) -> None:
        with self.assertRaises(ValueError):
            norm_ppf(-0.1)
        with self.assertRaises(ValueError):
            norm_ppf(1.1)


# ---------------------------------------------------------------------------
# Multiple-testing correction
# ---------------------------------------------------------------------------
class TestAdjustAgainstR(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.reference = json.loads(R_REFERENCE.read_text(encoding="utf-8"))
        cls.labels, cls.pvals = read_demo()

    def test_demo_pvalues_are_synthetic(self) -> None:
        with DATA.open(newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertEqual(len(rows), 20)
        for row in rows:
            self.assertEqual(row["dataset"], "synthetic_demo_only")

    def test_matches_r_4_6_1_bit_for_bit(self) -> None:
        r_methods = {"bonferroni": "bonferroni", "holm": "holm", "hochberg": "hochberg",
                     "hommel": "hommel", "bh": "BH", "by": "BY"}
        for key, r_key in r_methods.items():
            ours = adjust_one(self.pvals, key)
            theirs = self.reference["adjusted"][r_key]
            self.assertEqual(len(ours), len(theirs))
            for i, (a, b) in enumerate(zip(ours, theirs)):
                self.assertAlmostEqual(
                    a, b, delta=1e-15, msg=f"{key} row {i}: python={a!r} R={b!r}"
                )

    def test_stress_vector_matches_r(self) -> None:
        r_methods = {"bonferroni": "bonferroni", "holm": "holm", "hochberg": "hochberg",
                     "hommel": "hommel", "bh": "BH", "by": "BY"}
        stress = self.reference["stress_p"]
        for key, r_key in r_methods.items():
            ours = adjust_one(stress, key)
            theirs = self.reference["stress_adjusted"][r_key]
            for i, (a, b) in enumerate(zip(ours, theirs)):
                self.assertAlmostEqual(a, b, delta=1e-15, msg=f"{key}[{i}]")

    def test_r_version_recorded(self) -> None:
        self.assertTrue(self.reference["r_version"].startswith("4.6"))


class TestAdjustProperties(unittest.TestCase):
    def setUp(self) -> None:
        _, self.p = read_demo()

    def test_all_methods_are_monotone_and_bounded(self) -> None:
        for method in METHODS:
            adj = adjust_one(self.p, method)
            for value in adj:
                self.assertGreaterEqual(value, 0.0)
                self.assertLessEqual(value, 1.0)
            order = sorted(range(len(self.p)), key=lambda i: (self.p[i], i))
            previous = 0.0
            for i in order:
                self.assertGreaterEqual(adj[i] + 1e-15, previous, msg=method)
                previous = adj[i]

    def test_identity_for_one_test(self) -> None:
        for method in METHODS:
            self.assertAlmostEqual(adjust_one([0.037], method)[0], 0.037, places=15)

    def test_boundary_pvalues(self) -> None:
        p = [0.0, 0.5, 1.0]
        for method in METHODS:
            adj = adjust_one(p, method)
            self.assertEqual(adj[2], 1.0, msg=method)
            self.assertLessEqual(adj[0], 1e-15, msg=method)
            self.assertLessEqual(adj[0], adj[1], msg=method)

    def test_fwer_methods_are_not_less_conservative_than_bh(self) -> None:
        # FWER control implies FDR control, so every FWER-adjusted p-value is at
        # least BH's.  Sidak equals m*p to first order and can undershoot BH by
        # a few ppm at rank 1, hence the small absolute tolerance.
        bh = benjamini_hochberg(self.p)
        for method in ("bonferroni", "holm", "hochberg", "hommel", "sidak"):
            other = adjust_one(self.p, method)
            for a, b in zip(other, bh):
                self.assertGreaterEqual(a + 1e-5, b, msg=method)

    def test_power_ordering_holm_hochberg_hommel(self) -> None:
        # Standard domination chain: Holm >= Hochberg >= Hommel pointwise.
        holm_v = holm(self.p)
        hommel_v = hommel(self.p)
        hochberg_v = hochberg(self.p)
        for h, hc, hm in zip(holm_v, hochberg_v, hommel_v):
            self.assertGreaterEqual(h + 1e-15, hc)
            self.assertGreaterEqual(hc + 1e-15, hm)

    def test_sidak_below_bonferroni_and_close_for_small_p(self) -> None:
        s = sidak(self.p)
        b = bonferroni(self.p)
        for a, c in zip(s, b):
            self.assertLessEqual(a, c + 1e-15)
        # 1 - (1-p)^n = n*p - n(n-1)p^2/2 + ... so the two agree tightly for
        # genuinely small p-values and diverge only in the far tail near 1.
        self.assertAlmostEqual(s[0], b[0], delta=1e-5)
        self.assertAlmostEqual(s[0], 1.0 - (1.0 - self.p[0]) ** 20, places=14)

    def test_order_is_preserved(self) -> None:
        shuffled = [0.9, 0.01, 0.4, 0.02]
        for method in METHODS:
            adj = adjust_one(shuffled, method)
            order = sorted(range(4), key=lambda i: shuffled[i])
            ranked = [adj[i] for i in order]
            self.assertEqual(ranked, sorted(ranked), msg=method)

    def test_ties_get_identical_adjusted_values(self) -> None:
        p = [0.01, 0.01, 0.04, 0.04, 0.2]
        for method in METHODS:
            adj = adjust_one(p, method)
            self.assertEqual(adj[0], adj[1], msg=method)
            self.assertEqual(adj[2], adj[3], msg=method)

    def test_hommel_with_n_larger_than_length(self) -> None:
        # R pads with ones when n > length(p); the ranking must not change.
        adj = adjust_one([0.01, 0.04], "hommel", n=5)
        self.assertAlmostEqual(adj[0], 0.05, places=14)

    def test_invalid_inputs(self) -> None:
        with self.assertRaises(ValueError):
            adjust_one([-0.1, 0.2], "bh")
        with self.assertRaises(ValueError):
            adjust_one([1.2], "bh")
        with self.assertRaises(ValueError):
            adjust_one([0.1], "nope")


class TestStorey(unittest.TestCase):
    def test_pi0_estimate(self) -> None:
        p = [i / 1000.0 for i in range(1, 101)]  # all small -> pi0 near 0
        self.assertLess(storey_pi0(p, lam=0.5), 0.05)
        p2 = [0.6 + i / 1000.0 for i in range(1, 301)]
        self.assertAlmostEqual(storey_pi0(p2, lam=0.5), 1.0, places=12)

    def test_small_sample_falls_back_to_bh(self) -> None:
        p = [0.001, 0.02, 0.2, 0.8]
        q, pi0, fallback = storey_qvalues(p, min_tests=20)
        self.assertTrue(fallback)
        self.assertEqual(q, benjamini_hochberg(p))

    def test_qvalues_on_a_large_panel(self) -> None:
        # 150 "signal" p-values below 0.01 plus 850 deterministic nulls spread
        # over (0, 1); pi0 should land near 0.85.
        signals = [i / 100000.0 for i in range(1, 151)]
        nulls = [((i * 37) % 1000) / 1000.0 for i in range(1, 851)]
        p = signals + nulls
        q, pi0, fallback = storey_qvalues(p, min_tests=20)
        self.assertFalse(fallback)
        self.assertGreaterEqual(pi0, 0.0)
        self.assertLessEqual(pi0, 1.0)
        self.assertEqual(len(q), len(p))
        for value in q:
            self.assertGreaterEqual(value, 0.0)
            self.assertLessEqual(value, 1.0)
        # monotonised in the p order
        order = sorted(range(len(p)), key=lambda i: p[i])
        ranked = [q[i] for i in order]
        self.assertEqual(ranked, sorted(ranked))


# ---------------------------------------------------------------------------
# Alpha spending
# ---------------------------------------------------------------------------
class TestSpendingFunctions(unittest.TestCase):
    def test_families_reach_alpha_at_t_one(self) -> None:
        for family, gamma in (("of", -4.0), ("pocock", -4.0), ("hsd", -4.0), ("hsd", 2.0)):
            self.assertAlmostEqual(spending(1.0, family, 0.05, gamma), 0.05, places=14)

    def test_of_closed_form(self) -> None:
        z = norm_ppf(1.0 - 0.05 / 4)
        for t in (0.2, 0.4, 0.6, 0.8, 1.0):
            expected = 2.0 * (2.0 - 2.0 * norm_cdf(z / t ** 0.5))
            self.assertAlmostEqual(spending(t, "of", 0.05), expected, places=15)

    def test_pocock_closed_form(self) -> None:
        import math

        for t in (0.25, 0.5, 0.75):
            expected = 0.05 * math.log(1.0 + (math.e - 1.0) * t)
            self.assertAlmostEqual(spending(t, "pocock"), expected, places=15)

    def test_hsd_gamma_zero_is_linear(self) -> None:
        for t in (0.1, 0.3, 0.55, 0.9):
            self.assertAlmostEqual(spending(t, "hsd", 0.05, 0.0), 0.05 * t, places=15)

    def test_spending_is_increasing(self) -> None:
        for family in ("of", "pocock", "hsd"):
            values = [spending(t / 20.0, family, 0.05, -2.0) for t in range(1, 21)]
            self.assertEqual(values, sorted(values), msg=family)

    def test_zero_and_invalid(self) -> None:
        self.assertEqual(spending(0.0, "of"), 0.0)
        with self.assertRaises(ValueError):
            spending(1.1, "of")
        with self.assertRaises(ValueError):
            spending(0.5, "bogus")


class TestGroupSequential(unittest.TestCase):
    LOOKS = [0.25, 0.5, 0.75, 1.0]
    OBF_CLASSIC = [4.333, 2.963, 2.359, 2.014]

    def test_obrien_fleming_matches_classic_table(self) -> None:
        bounds = solve_boundaries(self.LOOKS, "of", 0.05)
        z = [b.z for b in bounds]
        for got, want in zip(z, self.OBF_CLASSIC):
            self.assertAlmostEqual(got, want, delta=2e-3, msg=f"{got:.4f} vs {want}")
        # and to four decimals
        for got, want in zip(z, [4.3326, 2.9631, 2.3591, 2.0141]):
            self.assertAlmostEqual(got, want, delta=5e-5)

    def test_cumulative_error_equals_alpha(self) -> None:
        for family, gamma in (("of", -4.0), ("pocock", -4.0), ("hsd", -2.0)):
            bounds = solve_boundaries(self.LOOKS, family, 0.05, gamma)
            self.assertAlmostEqual(bounds[-1].cum_alpha, 0.05, delta=1e-12, msg=family)
            recomputed = crossing_probability([b.z for b in bounds], self.LOOKS)
            self.assertAlmostEqual(recomputed, 0.05, delta=2e-9, msg=family)

    def test_increments_sum_to_total(self) -> None:
        bounds = solve_boundaries(self.LOOKS, "pocock", 0.05)
        total = sum(b.delta_alpha for b in bounds)
        self.assertAlmostEqual(total, 0.05, delta=1e-12)
        for b in bounds:
            self.assertGreater(b.delta_alpha, 0.0)

    def test_nominal_p_matches_z(self) -> None:
        bounds = solve_boundaries(self.LOOKS, "of", 0.05)
        for b in bounds:
            self.assertAlmostEqual(b.p_nominal, two_sided_p(b.z), delta=1e-13)

    def test_boundaries_decrease(self) -> None:
        for family in ("of", "pocock", "hsd"):
            z = [b.z for b in solve_boundaries(self.LOOKS, family, 0.05, -2.0)]
            self.assertEqual(z, sorted(z, reverse=True), msg=family)

    def test_two_and_five_looks(self) -> None:
        two = solve_boundaries([0.5, 1.0], "of", 0.05)
        self.assertAlmostEqual(two[-1].cum_alpha, 0.05, delta=1e-12)
        self.assertGreater(two[0].z, two[1].z)
        five = solve_boundaries([0.2, 0.4, 0.6, 0.8, 1.0], "of", 0.05)
        self.assertAlmostEqual(five[-1].cum_alpha, 0.05, delta=1e-12)
        self.assertAlmostEqual(five[0].z, 4.8769, delta=2e-3)

    def test_pocock_boundary_is_nearly_flat(self) -> None:
        z = [b.z for b in solve_boundaries(self.LOOKS, "pocock", 0.05)]
        self.assertLess(max(z) - min(z), 0.05)

    def test_partial_information_stops_early(self) -> None:
        bounds = solve_boundaries([0.25, 0.5], "of", 0.05)
        self.assertLess(bounds[-1].cum_alpha, 0.05)
        self.assertAlmostEqual(bounds[-1].cum_alpha, spending(0.5, "of"), delta=1e-12)

    def test_invalid_schedules(self) -> None:
        with self.assertRaises(ValueError):
            solve_boundaries([], "of")
        with self.assertRaises(ValueError):
            solve_boundaries([0.5, 0.5], "of")
        with self.assertRaises(ValueError):
            solve_boundaries([0.5, 1.2], "of")

    def test_alpha_scale(self) -> None:
        tight = solve_boundaries(self.LOOKS, "of", 0.01)
        loose = solve_boundaries(self.LOOKS, "of", 0.10)
        self.assertGreater(tight[0].z, loose[0].z)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
class TestSvg(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.labels, cls.pvals = read_demo()
        cls.adjusted = {m: adjust_one(cls.pvals, m) for m in ("bonferroni", "holm", "bh", "by")}
        cls.designs = [
            ("of", "O'Brien-Fleming", solve_boundaries([0.25, 0.5, 0.75, 1.0], "of", 0.05)),
            ("pocock", "Pocock", solve_boundaries([0.25, 0.5, 0.75, 1.0], "pocock", 0.05)),
            ("hsd", "HSD (gamma = -2)", solve_boundaries([0.25, 0.5, 0.75, 1.0], "hsd", 0.05, -2.0)),
        ]

    def test_fdr_svg_is_well_formed(self) -> None:
        svg = fdr_comparison_svg(self.labels, self.pvals, self.adjusted)
        doc = xml.dom.minidom.parseString(svg)
        self.assertEqual(doc.documentElement.tagName, "svg")
        self.assertIn("Bonferroni", svg)

    def test_spending_svg_is_well_formed(self) -> None:
        svg = alpha_spending_svg(self.designs)
        doc = xml.dom.minidom.parseString(svg)
        self.assertEqual(doc.documentElement.tagName, "svg")
        self.assertIn("O'Brien-Fleming", svg)

    def test_svg_is_byte_deterministic(self) -> None:
        a = fdr_comparison_svg(self.labels, self.pvals, self.adjusted)
        b = fdr_comparison_svg(self.labels, self.pvals, self.adjusted)
        self.assertEqual(a.encode(), b.encode())
        c = alpha_spending_svg(self.designs)
        d = alpha_spending_svg(self.designs)
        self.assertEqual(c.encode(), d.encode())

    def test_committed_gallery_matches_fresh_render(self) -> None:
        fresh = fdr_comparison_svg(self.labels, self.pvals, self.adjusted)
        committed = (ROOT / "gallery" / "fdr_comparison_demo.svg").read_text(encoding="utf-8")
        self.assertEqual(fresh, committed)
        fresh2 = alpha_spending_svg(self.designs)
        committed2 = (ROOT / "gallery" / "alpha_spending_demo.svg").read_text(encoding="utf-8")
        self.assertEqual(fresh2, committed2)

    def test_no_timestamps_or_random_ids(self) -> None:
        svg = fdr_comparison_svg(self.labels, self.pvals, self.adjusted)
        self.assertNotRegex(svg, r"20\d\d-\d\d-\d\d")
        self.assertNotRegex(svg, r"\bid=\"[a-z0-9]{6,}\"")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
class TestCli(unittest.TestCase):
    def run_cli(self, *args: str) -> subprocess.CompletedProcess:
        env = dict(os.environ)
        env["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + env.get("PYTHONPATH", "")
        return subprocess.run(
            [sys.executable, "-m", "fdr_calc.cli", *args],
            capture_output=True,
            text=True,
            cwd=str(ROOT),
            env=env,
            check=False,
        )

    def test_version(self) -> None:
        res = self.run_cli("--version")
        self.assertEqual(res.returncode, 0)
        self.assertIn(__version__, res.stdout)

    def test_adjust_markdown(self) -> None:
        res = self.run_cli("adjust", str(DATA), "--label-col", "test_id")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("Bonferroni", res.stdout)
        self.assertIn("BH (FDR)", res.stdout)
        self.assertIn("| B01 |", res.stdout)
        self.assertIn("Synthetic teaching data only", res.stdout)

    def test_adjust_json_and_methods(self) -> None:
        res = self.run_cli(
            "adjust", str(DATA), "--format", "json", "--methods", "bh,sidak", "--alpha", "0.1"
        )
        self.assertEqual(res.returncode, 0, res.stderr)
        payload = json.loads(res.stdout)
        self.assertEqual(payload["meta"]["alpha"], 0.1)
        self.assertEqual(payload["meta"]["n_tests"], 20)
        self.assertIn("sidak", payload["rows"][0])
        self.assertEqual(payload["rejections"]["bh"], 7)

    def test_adjust_latex_and_html_and_csv(self) -> None:
        for fmt, needle in (("latex", "\\toprule"), ("html", "<table>"), ("csv", "test,p,")):
            res = self.run_cli("adjust", str(DATA), "--format", fmt)
            self.assertEqual(res.returncode, 0, res.stderr)
            self.assertIn(needle, res.stdout)

    def test_adjust_writes_svg(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "fdr.svg"
            res = self.run_cli("adjust", str(DATA), "--svg", str(out))
            self.assertEqual(res.returncode, 0, res.stderr)
            self.assertTrue(out.exists())
            xml.dom.minidom.parseString(out.read_text(encoding="utf-8"))

    def test_qvalue(self) -> None:
        res = self.run_cli("qvalue", str(DATA), "--format", "json")
        self.assertEqual(res.returncode, 0, res.stderr)
        payload = json.loads(res.stdout)
        self.assertEqual(len(payload["rows"]), 20)
        self.assertIn("pi0", payload["meta"])
        self.assertTrue(0.0 <= payload["meta"]["pi0"] <= 1.0)

    def test_spending_all_families(self) -> None:
        res = self.run_cli("spending", "--family", "all", "--gamma", "-2", "--format", "json")
        self.assertEqual(res.returncode, 0, res.stderr)
        payload = json.loads(res.stdout)
        for family in ("of", "pocock", "hsd"):
            rows = payload["families"][family]
            self.assertEqual(len(rows), 4)
            self.assertAlmostEqual(rows[-1]["cum_alpha"], 0.05, delta=1e-11)
        self.assertAlmostEqual(payload["families"]["of"][0]["z"], 4.3326, delta=5e-4)

    def test_spending_latex(self) -> None:
        res = self.run_cli("spending", "--family", "of", "--format", "latex")
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("booktabs", res.stdout)
        self.assertIn("4.3326", res.stdout)

    def test_errors_are_reported(self) -> None:
        res = self.run_cli("adjust", str(DATA), "--methods", "nope")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("unknown method", res.stderr)
        res = self.run_cli("adjust", str(DATA), "--p-col", "missing")
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("not found", res.stderr)


# ---------------------------------------------------------------------------
# R cross-check (skipped when Rscript is unavailable)
# ---------------------------------------------------------------------------
@unittest.skipUnless(shutil.which("Rscript"), "Rscript not installed")
class TestRCrossCheck(unittest.TestCase):
    def test_r_and_python_agree(self) -> None:
        _, pvals = read_demo()
        looks = [0.25, 0.5, 0.75, 1.0]
        bounds = solve_boundaries(looks, "of", 0.05)
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            bounds_csv = tmpdir / "bounds.csv"
            bounds_csv.write_text(
                "t,z\n" + "".join(f"{b.t},{b.z!r}\n" for b in bounds), encoding="utf-8"
            )
            out_json = tmpdir / "r.json"
            res = subprocess.run(
                [
                    "Rscript",
                    str(ROOT / "examples" / "r_fdr_cross_check.R"),
                    f"--csv={DATA}",
                    f"--out={out_json}",
                    f"--bounds={bounds_csv}",
                ],
                capture_output=True,
                text=True,
                cwd=str(ROOT),
                check=False,
            )
            self.assertEqual(res.returncode, 0, res.stdout + res.stderr)
            payload = json.loads(out_json.read_text(encoding="utf-8"))

        for key, r_key in (
            ("bonferroni", "bonferroni"),
            ("holm", "holm"),
            ("hochberg", "hochberg"),
            ("hommel", "hommel"),
            ("bh", "BH"),
            ("by", "BY"),
        ):
            ours = adjust_one(pvals, key)
            theirs = payload["adjusted"][r_key]
            for i, (a, b) in enumerate(zip(ours, theirs)):
                self.assertAlmostEqual(a, b, delta=1e-15, msg=f"{key}[{i}]")

        # R recomputed the spending curve from the closed forms.
        for t, r_value in zip(looks, payload["spending"]["of"]):
            self.assertAlmostEqual(spending(t, "of"), r_value, delta=1e-15)

        # mvtnorm, when available, confirms the boundary has type I error 0.05.
        if payload["mvtnorm"]["available"]:
            self.assertTrue(payload["mvtnorm"]["pass"])
            self.assertAlmostEqual(payload["mvtnorm"]["cumulative"], 0.05, delta=5e-6)


# ---------------------------------------------------------------------------
# Repository hygiene
# ---------------------------------------------------------------------------
URL_RE = re.compile(r"https://jikeyan\.cn/[^\s\)\"'<>\]]*")


def repo_text_files() -> list[Path]:
    skip = {".git", "build", "dist", "__pycache__", ".ruff_cache", "node_modules"}
    out = []
    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        if any(part in skip for part in path.parts):
            continue
        if path.suffix.lower() in {".png", ".jpg", ".jpeg", ".gif", ".whl", ".pyc", ".zip"}:
            continue
        out.append(path)
    return sorted(out)


def sitemap_urls() -> set[str]:
    found: set[str] = set()
    for path in sorted(SITEMAP_DIR.glob("sitemap-*.xml")):
        text = path.read_text(encoding="utf-8", errors="replace")
        found.update(re.findall(r"<loc>([^<]+)</loc>", text))
    return found


@unittest.skipUnless(SITEMAP_DIR.exists(), "local jikeyan sitemap not available")
class TestJikeyanUrls(unittest.TestCase):
    def test_every_jikeyan_url_exists_in_the_sitemap(self) -> None:
        known = sitemap_urls()
        self.assertGreater(len(known), 50000, "sitemap looks truncated")
        bad = []
        for path in repo_text_files():
            try:
                text = path.read_text(encoding="utf-8")
            except UnicodeDecodeError:
                continue
            for url in URL_RE.findall(text):
                url = url.rstrip(".,;")
                if url not in known:
                    bad.append((path.relative_to(ROOT), url))
        self.assertEqual(bad, [], f"{len(bad)} dead jikeyan.cn URLs: {bad[:10]}")

    def test_readme_links_are_present(self) -> None:
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        urls = URL_RE.findall(readme)
        self.assertGreater(len(urls), 8)


class TestCompliance(unittest.TestCase):
    BANNED = [
        (r"(?i)\bSCI-?Hub\b", "piracy/paywall bypass"),
        (r"(?i)\bzotero\b", "Zotero endorsement"),
        (r"(?i)\bJCR\b", "JCR quartile claim"),
        (r"中科院(分区|文献情报)", "CAS partition claim"),
        (r"(?i)impact\s+factor\s*(of|=|:|is)?\s*\d", "impact factor value"),
        (r"(?i)影响因子\s*(为|是|=|:)?\s*\d", "impact factor value"),
        (r"(?i)\b(salary|pay\s*scale|compensation\s+package)\b", "salary content"),
        (r"工资|薪酬|待遇", "salary content"),
        (r"(?i)officially\s+endorsed\s+by\s+(the\s+)?hospital", "hospital endorsement"),
        (r"医院官方(背书|推荐)", "hospital endorsement"),
        (r"(?i)\bdiagnose\s+(and|&)\s+treat\b", "clinical advice"),
    ]

    def test_no_banned_patterns(self) -> None:
        hits = []
        for path in repo_text_files():
            if path.relative_to(ROOT).parts[0] == "tests":
                continue  # the patterns themselves live here
            try:
                text = path.read_text(encoding="utf-8")
            except UnicodeDecodeError:
                continue
            for pattern, why in self.BANNED:
                for match in re.finditer(pattern, text):
                    line = text[: match.start()].count("\n") + 1
                    hits.append((str(path.relative_to(ROOT)), line, why, match.group(0)))
        self.assertEqual(hits, [], f"compliance violations: {hits[:5]}")

    def test_disclaimer_is_present(self) -> None:
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("synthetic", readme.lower())
        self.assertIn("not", readme.lower())

    def test_package_declares_no_runtime_dependencies(self) -> None:
        pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
        self.assertIn("dependencies = []", pyproject)
        self.assertIn("requires-python = \">=3.10\"", pyproject)

    def test_source_imports_only_the_standard_library(self) -> None:
        allowed = {
            "__future__", "math", "csv", "io", "json", "argparse", "sys", "pathlib",
            "dataclasses", "typing", "fdr_calc",
        }
        bad = []
        for path in sorted((ROOT / "src" / "fdr_calc").glob("*.py")):
            for line in path.read_text(encoding="utf-8").splitlines():
                m = re.match(r"^(?:from|import)\s+([A-Za-z_][A-Za-z0-9_]*)", line)
                if m and m.group(1) not in allowed:
                    bad.append((path.name, line.strip()))
        self.assertEqual(bad, [], f"third-party imports: {bad}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
