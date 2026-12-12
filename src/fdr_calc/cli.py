"""``fdr-calc`` command line interface."""

from __future__ import annotations

import argparse
import csv
import io
import sys
from pathlib import Path
from typing import Sequence

from . import __version__
from .adjust import METHODS, adjust_one, storey_pi0, storey_qvalues
from .formatters import (
    Table,
    fmt_num,
    quantize,
    render_html,
    render_latex,
    render_markdown,
    table_from_values,
    to_json,
)
from .group_sequential import FAMILIES, solve_boundaries, spending
from .svg_plots import alpha_spending_svg, fdr_comparison_svg

NOTE = (
    "Synthetic teaching data only. No patient records, no clinical advice, "
    "and no regulatory decision support."
)

_METHOD_LABELS = {
    "bonferroni": "Bonferroni",
    "holm": "Holm",
    "hochberg": "Hochberg",
    "hommel": "Hommel",
    "sidak": "Sidak",
    "bh": "BH (FDR)",
    "by": "BY (FDR)",
}

_FAMILY_LABELS = {
    "of": "O'Brien-Fleming",
    "pocock": "Pocock",
    "hsd": "HSD",
}


def _read_pvalues(path: Path, p_col: str, label_col: str | None) -> tuple[list[str], list[float]]:
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise SystemExit(f"error: {path} has no header row")
        if p_col not in reader.fieldnames:
            raise SystemExit(
                f"error: column {p_col!r} not found; available: {', '.join(reader.fieldnames)}"
            )
        if label_col is not None and label_col not in reader.fieldnames:
            raise SystemExit(
                f"error: column {label_col!r} not found; available: {', '.join(reader.fieldnames)}"
            )
        labels, values = [], []
        for row in reader:
            raw = (row.get(p_col) or "").strip()
            if not raw:
                continue
            try:
                p = float(raw)
            except ValueError as exc:
                raise SystemExit(f"error: cannot parse {raw!r} as a p-value") from exc
            if not 0.0 <= p <= 1.0:
                raise SystemExit(f"error: p-value {raw!r} outside [0, 1]")
            values.append(p)
            if label_col is not None:
                labels.append((row.get(label_col) or "").strip())
            else:
                labels.append((row.get(reader.fieldnames[0]) or "").strip())
    if not values:
        raise SystemExit("error: no p-values found")
    return labels, values


def _emit(text: str, output: str | None) -> None:
    if output:
        Path(output).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)


def _render(table: Table, fmt: str) -> str:
    if fmt == "md":
        return render_markdown(table)
    if fmt == "latex":
        return render_latex(table)
    if fmt == "html":
        return render_html(table)
    raise SystemExit(f"error: unsupported table format {fmt!r}")


def _summary_table(summary: list[tuple[str, int, float]]) -> Table:
    return table_from_values(
        "Rejections at alpha",
        ["Method", "Family", "Rejected", "Alpha"],
        summary,
    )


def cmd_adjust(args: argparse.Namespace) -> int:
    labels, pvals = _read_pvalues(Path(args.csv), args.p_col, args.label_col)
    methods = [m.strip().lower() for m in args.methods.split(",") if m.strip()]
    for m in methods:
        if m not in METHODS:
            raise SystemExit(f"error: unknown method {m!r}; choose from {', '.join(METHODS)}")

    adjusted = {m: adjust_one(pvals, m) for m in methods}
    rejections = {m: sum(1 for v in adjusted[m] if v <= args.alpha) for m in methods}

    if args.svg:
        plot = fdr_comparison_svg(
            labels,
            pvals,
            {m: adjusted[m] for m in methods if m in ("bonferroni", "holm", "bh", "by")},
            args.alpha,
        )
        Path(args.svg).write_text(plot, encoding="utf-8")

    if args.format == "json":
        payload = {
            "meta": {
                "tool": "fdr-calc",
                "version": __version__,
                "alpha": quantize(args.alpha),
                "n_tests": len(pvals),
                "methods": methods,
                "dataset": "synthetic_demo_only" if "synthetic" in args.csv else "input",
                "note": NOTE,
            },
            "rows": [
                {
                    "test": labels[i],
                    "p": quantize(pvals[i]),
                    **{m: quantize(adjusted[m][i]) for m in methods},
                }
                for i in range(len(pvals))
            ],
            "rejections": {m: rejections[m] for m in methods},
        }
        _emit(to_json(payload), args.output)
        return 0

    if args.format == "csv":
        header = ["test", "p"] + methods
        rows = [
            [labels[i], fmt_num(pvals[i], 12)] + [fmt_num(adjusted[m][i], 12) for m in methods]
            for i in range(len(pvals))
        ]
        buf = io.StringIO()
        writer = csv.writer(buf, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
        _emit(buf.getvalue(), args.output)
        return 0

    table = table_from_values(
        f"Multiple-testing correction ({len(pvals)} tests, alpha = {args.alpha:g})",
        ["Test", "p"] + [_METHOD_LABELS[m] for m in methods],
        [
            [labels[i], fmt_num(pvals[i], 4)]
            + [fmt_num(adjusted[m][i], 4) for m in methods]
            for i in range(len(pvals))
        ],
    )
    summary = [
        ( _METHOD_LABELS[m], "FWER" if m in ("bonferroni", "holm", "hochberg", "hommel", "sidak") else "FDR", rejections[m], fmt_num(args.alpha, 4))
        for m in methods
    ]
    text = _render(table, args.format)
    text += "\n" + _render(_summary_table(summary), args.format)
    text += f"\n_{NOTE}_\n"
    _emit(text, args.output)
    return 0


def cmd_qvalue(args: argparse.Namespace) -> int:
    labels, pvals = _read_pvalues(Path(args.csv), args.p_col, args.label_col)
    qvals, pi0, fallback = storey_qvalues(pvals, lam=args.lam)
    if args.format == "json":
        payload = {
            "meta": {
                "tool": "fdr-calc",
                "version": __version__,
                "alpha": quantize(args.alpha),
                "n_tests": len(pvals),
                "lambda": quantize(args.lam),
                "pi0": quantize(pi0),
                "fallback_to_bh": fallback,
                "note": NOTE,
            },
            "rows": [
                {"test": labels[i], "p": quantize(pvals[i]), "qvalue": quantize(qvals[i])}
                for i in range(len(pvals))
            ],
            "rejections": sum(1 for q in qvals if q <= args.alpha),
        }
        _emit(to_json(payload), args.output)
        return 0

    table = table_from_values(
        f"Storey q-values (pi0 = {pi0:.3f}"
        + (", small-sample fallback to BH" if fallback else "")
        + ")",
        ["Test", "p", "q-value"],
        [
            [labels[i], fmt_num(pvals[i], 4), fmt_num(qvals[i], 4)]
            for i in range(len(pvals))
        ],
    )
    text = _render(table, "md")
    text += (
        f"\n_Rejected at alpha = {args.alpha:g}: "
        f"{sum(1 for q in qvals if q <= args.alpha)} of {len(qvals)}._\n"
    )
    text += f"_{NOTE}_\n"
    _emit(text, args.output)
    return 0


def _parse_looks(text: str) -> list[float]:
    try:
        looks = [float(x) for x in text.split(",") if x.strip()]
    except ValueError as exc:
        raise SystemExit(f"error: cannot parse --looks {text!r}") from exc
    if not looks:
        raise SystemExit("error: --looks needs at least one information fraction")
    return looks


def cmd_spending(args: argparse.Namespace) -> int:
    looks = _parse_looks(args.looks)
    families = [f.strip().lower() for f in args.family.split(",") if f.strip()]
    if families == ["all"]:
        families = list(FAMILIES)
    for fam in families:
        if fam not in FAMILIES:
            raise SystemExit(
                f"error: unknown spending family {fam!r}; choose from of, pocock, hsd, all"
            )

    designs = {
        fam: solve_boundaries(looks, fam, args.alpha, args.gamma) for fam in families
    }

    if args.svg:
        labelled = [
            (
                fam,
                _FAMILY_LABELS[fam]
                + (f" (gamma = {args.gamma:g})" if fam == "hsd" else ""),
                designs[fam],
            )
            for fam in families
        ]
        Path(args.svg).write_text(alpha_spending_svg(labelled, args.alpha), encoding="utf-8")

    if args.format == "json":
        payload = {
            "meta": {
                "tool": "fdr-calc",
                "version": __version__,
                "alpha": quantize(args.alpha),
                "looks": [quantize(t) for t in looks],
                "gamma": quantize(args.gamma),
                "families": families,
                "note": NOTE,
            },
            "families": {
                fam: [
                    {
                        "look": b.look,
                        "t": quantize(b.t),
                        "cum_alpha": quantize(b.cum_alpha),
                        "delta_alpha": quantize(b.delta_alpha),
                        "z": quantize(b.z),
                        "p_nominal": quantize(b.p_nominal),
                    }
                    for b in designs[fam]
                ]
                for fam in families
            },
            "spending_curve": {
                fam: [
                    {"t": quantize(t), "cum_alpha": quantize(spending(t, fam, args.alpha, args.gamma))}
                    for t in looks
                ]
                for fam in families
            },
        }
        _emit(to_json(payload), args.output)
        return 0

    blocks = []
    for fam in families:
        label = _FAMILY_LABELS[fam]
        if fam == "hsd":
            label = f"HSD (gamma = {args.gamma:g})"
        title = f"{label} alpha-spending boundary (alpha = {args.alpha:g})"
        table = table_from_values(
            title,
            ["Look", "t", "Cumulative alpha", "Incremental alpha", "Critical z", "Nominal p (two-sided)"],
            [
                [
                    str(b.look),
                    fmt_num(b.t, 4),
                    fmt_num(b.cum_alpha, 6),
                    fmt_num(b.delta_alpha, 6),
                    fmt_num(b.z, 6),
                    fmt_num(b.p_nominal, 6),
                ]
                for b in designs[fam]
            ],
        )
        blocks.append(_render(table, args.format))
    notes = (
        f"_{NOTE}_\n"
        "_Cumulative alpha equals the spending function by construction; "
        "z solves the Armitage-McPherson-Rowe recursion with independent increments._\n"
    )
    _emit("\n".join(blocks) + notes, args.output)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="fdr-calc",
        description=(
            "Zero-dependency multiple-testing correction (FWER/FDR) and "
            "group-sequential alpha-spending boundaries."
        ),
    )
    parser.add_argument("--version", action="version", version=f"fdr-calc {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_adj = sub.add_parser("adjust", help="adjusted p-values for FWER/FDR methods")
    p_adj.add_argument("csv", help="CSV file with a p-value column")
    p_adj.add_argument("--p-col", default="p_value", help="name of the p-value column")
    p_adj.add_argument("--label-col", default=None, help="name of the row-label column")
    p_adj.add_argument(
        "--methods",
        default="bonferroni,holm,hochberg,hommel,sidak,bh,by",
        help="comma separated methods",
    )
    p_adj.add_argument("--alpha", type=float, default=0.05)
    p_adj.add_argument("--format", choices=["md", "latex", "html", "csv", "json"], default="md")
    p_adj.add_argument("--output", default=None)
    p_adj.add_argument("--svg", default=None, help="write the comparison figure here")
    p_adj.set_defaults(func=cmd_adjust)

    p_q = sub.add_parser("qvalue", help="Storey pi0 and q-values")
    p_q.add_argument("csv")
    p_q.add_argument("--p-col", default="p_value")
    p_q.add_argument("--label-col", default=None)
    p_q.add_argument("--alpha", type=float, default=0.05)
    p_q.add_argument("--lam", type=float, default=0.5, help="lambda for the pi0 estimate")
    p_q.add_argument("--format", choices=["md", "json"], default="md")
    p_q.add_argument("--output", default=None)
    p_q.set_defaults(func=cmd_qvalue)

    p_sp = sub.add_parser("spending", help="Lan-DeMets alpha-spending boundaries")
    p_sp.add_argument("--looks", default="0.25,0.5,0.75,1.0", help="information fractions")
    p_sp.add_argument("--alpha", type=float, default=0.05)
    p_sp.add_argument("--family", default="all", help="of, pocock, hsd or all")
    p_sp.add_argument("--gamma", type=float, default=-4.0, help="HSD gamma")
    p_sp.add_argument("--format", choices=["md", "latex", "html", "json"], default="md")
    p_sp.add_argument("--output", default=None)
    p_sp.add_argument("--svg", default=None)
    p_sp.set_defaults(func=cmd_spending)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
