#!/usr/bin/env python3
"""Regenerate everything under ``gallery/`` from the bundled synthetic data.

Run from the repository root:

    python3 scripts/build_gallery.py

The script is byte-deterministic: no timestamps, no locale-dependent
formatting, no unordered containers in the output path.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from fdr_calc.adjust import adjust_one  # noqa: E402
from fdr_calc.cli import _read_pvalues, _render  # noqa: E402
from fdr_calc.formatters import table_from_values  # noqa: E402
from fdr_calc.group_sequential import solve_boundaries  # noqa: E402
from fdr_calc.svg_plots import alpha_spending_svg, fdr_comparison_svg  # noqa: E402

DATA = ROOT / "data" / "biomarker_pvalues_synthetic.csv"
GALLERY = ROOT / "gallery"
ALPHA = 0.05
LOOKS = [0.25, 0.5, 0.75, 1.0]


def build_fdr() -> None:
    labels, pvals = _read_pvalues(DATA, "p_value", "test_id")
    methods = ["bonferroni", "holm", "hochberg", "hommel", "sidak", "bh", "by"]
    adjusted = {m: adjust_one(pvals, m) for m in methods}

    table = table_from_values(
        "Multiple-testing correction of 20 synthetic biomarker p-values (alpha = 0.05)",
        ["Test", "p", "Bonferroni", "Holm", "Hochberg", "Hommel", "Sidak", "BH (FDR)", "BY (FDR)"],
        [
            [labels[i], pvals[i], *[adjusted[m][i] for m in methods]]
            for i in range(len(pvals))
        ],
        digits=4,
        notes=[
            "All p-values are synthetic (synthetic_demo_only); no patient data.",
            "Adjusted p-values match R 4.6.1 stats::p.adjust() for bonferroni, holm, hochberg, hommel, BH and BY.",
        ],
    )
    (GALLERY / "fdr_table_demo.md").write_text(_render(table, "md"), encoding="utf-8")

    svg = fdr_comparison_svg(
        labels,
        pvals,
        {k: adjusted[k] for k in ("bonferroni", "holm", "bh", "by")},
        alpha=ALPHA,
    )
    (GALLERY / "fdr_comparison_demo.svg").write_text(svg, encoding="utf-8")


def build_spending() -> None:
    designs = [
        ("of", "O'Brien-Fleming", solve_boundaries(LOOKS, "of", ALPHA)),
        ("pocock", "Pocock", solve_boundaries(LOOKS, "pocock", ALPHA)),
        ("hsd", "HSD (gamma = -2)", solve_boundaries(LOOKS, "hsd", ALPHA, -2.0)),
    ]
    rows = []
    for _, label, bounds in designs:
        for b in bounds:
            rows.append([label, b.look, b.t, b.cum_alpha, b.delta_alpha, b.z, b.p_nominal])
    table = table_from_values(
        "Lan-DeMets alpha-spending boundaries, four equally spaced looks (two-sided alpha = 0.05)",
        ["Design", "Look", "t", "Cumulative alpha", "Incremental alpha", "Critical z", "Nominal p"],
        rows,
        digits=5,
        notes=[
            "O'Brien-Fleming boundaries reproduce the classical table 4.333 / 2.963 / 2.359 / 2.014.",
            "Cumulative alpha at the final look equals 0.05 exactly by construction.",
        ],
    )
    (GALLERY / "spending_table_demo.md").write_text(_render(table, "md"), encoding="utf-8")

    svg = alpha_spending_svg(designs, alpha=ALPHA)
    (GALLERY / "alpha_spending_demo.svg").write_text(svg, encoding="utf-8")


def main() -> int:
    GALLERY.mkdir(exist_ok=True)
    build_fdr()
    build_spending()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
