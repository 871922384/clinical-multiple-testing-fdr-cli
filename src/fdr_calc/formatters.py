"""Publication-ready table renderers (Markdown, LaTeX booktabs, HTML, CSV, JSON).

All numeric output is quantised with :func:`quantize` so that a rendered table
is byte-identical on macOS, Linux and Windows: floating point values are
rounded to 12 significant digits, which is far below any reported precision
while removing the last-ulp differences between C libraries.
"""

from __future__ import annotations

import csv
import io
import json
from dataclasses import dataclass, field
from typing import Iterable, Sequence

__all__ = [
    "Table",
    "quantize",
    "fmt_num",
    "render_markdown",
    "render_latex",
    "render_html",
    "render_csv",
    "to_json",
]

DIGITS = 12


def quantize(x: float, digits: int = DIGITS) -> float:
    """Round to ``digits`` significant digits (idempotent, deterministic)."""
    if x != x or x in (float("inf"), float("-inf")):
        return float("nan") if x != x else x
    if x == 0.0:
        return 0.0
    return float(f"%.{digits}g" % x)


def fmt_num(x: float, digits: int = 6) -> str:
    """Compact, deterministic number formatting for tables."""
    if x != x:
        return "NA"
    if x in (float("inf"), float("-inf")):
        return "inf" if x > 0 else "-inf"
    out = f"%.{digits}g" % x
    return "0" if out in ("-0", "-0.0") else out


@dataclass
class Table:
    """A minimal table model shared by every exporter."""

    title: str
    columns: Sequence[str]
    rows: Sequence[Sequence[str]]
    notes: Sequence[str] = field(default_factory=tuple)
    align: str = "l"  # first column alignment, the rest are 'r'

    def numeric_flags(self) -> list[bool]:
        return [False] + [True] * (len(self.columns) - 1)


def _escape_md(text: str) -> str:
    return text.replace("|", "\\|")


def _escape_latex(text: str) -> str:
    out = []
    for ch in text:
        if ch in "&%$#_{}":
            out.append("\\" + ch)
        elif ch == "~":
            out.append("\\textasciitilde{}")
        elif ch == "^":
            out.append("\\textasciicircum{}")
        elif ch == "\\":
            out.append("\\textbackslash{}")
        else:
            out.append(ch)
    return "".join(out)


def _escape_html(text: str) -> str:
    return (
        text.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def render_markdown(table: Table) -> str:
    lines = [f"**{table.title}**", ""]
    head = "| " + " | ".join(_escape_md(c) for c in table.columns) + " |"
    rule = "|" + "|".join(
        ["---" if i == 0 else "---:" for i in range(len(table.columns))]
    ) + "|"
    lines.append(head)
    lines.append(rule)
    for row in table.rows:
        lines.append("| " + " | ".join(_escape_md(c) for c in row) + " |")
    if table.notes:
        lines.append("")
        for note in table.notes:
            lines.append(f"_{note}_")
    return "\n".join(lines) + "\n"


def render_latex(table: Table, caption: str | None = None) -> str:
    ncol = len(table.columns)
    spec = table.align + "r" * (ncol - 1)
    out = [
        "% Requires \\usepackage{booktabs}",
        "\\begin{table}[htbp]",
        "\\centering",
        f"\\caption{{{_escape_latex(caption or table.title)}}}",
        f"\\begin{{tabular}}{{{spec}}}",
        "\\toprule",
        " & ".join(_escape_latex(c) for c in table.columns) + " \\\\",
        "\\midrule",
    ]
    for row in table.rows:
        out.append(" & ".join(_escape_latex(c) for c in row) + " \\\\")
    out.append("\\bottomrule")
    out.append("\\end{tabular}")
    if table.notes:
        out.append("\\par\\smallskip")
        out.append(
            "\\footnotesize " + " ".join(_escape_latex(n) for n in table.notes)
        )
    out.append("\\end{table}")
    return "\n".join(out) + "\n"


def render_html(table: Table) -> str:
    out = [
        "<!doctype html>",
        '<html lang="en"><head><meta charset="utf-8">',
        f"<title>{_escape_html(table.title)}</title>",
        "<style>",
        "  body{font-family:Calibri,Carlito,'Segoe UI',Arial,sans-serif;margin:24px;color:#111}",
        "  table{border-collapse:collapse;font-size:11pt}",
        "  caption{caption-side:top;text-align:left;font-weight:600;padding-bottom:8px}",
        "  th{border-top:2px solid #111;border-bottom:1px solid #111;padding:4px 10px;background:#fff}",
        "  td{padding:3px 10px}",
        "  tr:last-child td{border-bottom:2px solid #111}",
        "  td:not(:first-child),th:not(:first-child){text-align:right}",
        "  .notes{font-size:9pt;color:#444;margin-top:8px}",
        "</style></head><body>",
        "<table>",
        f"<caption>{_escape_html(table.title)}</caption>",
        "<thead><tr>" + "".join(f"<th>{_escape_html(c)}</th>" for c in table.columns) + "</tr></thead>",
        "<tbody>",
    ]
    for row in table.rows:
        out.append("<tr>" + "".join(f"<td>{_escape_html(c)}</td>" for c in row) + "</tr>")
    out.append("</tbody></table>")
    if table.notes:
        out.append('<p class="notes">' + "<br>".join(_escape_html(n) for n in table.notes) + "</p>")
    out.append("</body></html>")
    return "\n".join(out) + "\n"


def render_csv(table: Table) -> str:
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(list(table.columns))
    writer.writerows([list(r) for r in table.rows])
    return buf.getvalue()


def to_json(payload: object, indent: int = 2) -> str:
    return json.dumps(payload, indent=indent, ensure_ascii=False, sort_keys=False) + "\n"


def table_from_values(
    title: str,
    columns: Sequence[str],
    rows: Iterable[Sequence[object]],
    digits: int = 6,
    notes: Sequence[str] = (),
) -> Table:
    """Build a Table, formatting floats with ``digits`` significant digits."""
    rendered = []
    for row in rows:
        rendered.append([c if isinstance(c, str) else fmt_num(float(c), digits) for c in row])
    return Table(title=title, columns=columns, rows=rendered, notes=notes)
