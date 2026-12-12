"""Deterministic, dependency-free SVG figures.

Both figures are written from scratch: no matplotlib, no fonts to embed, no
timestamps, no random seeds, and every coordinate is formatted with a fixed
number of decimals.  Rendering the same inputs twice therefore produces the
same bytes, which CI checks with ``git diff --exit-code``.
"""

from __future__ import annotations

import math
from typing import Sequence

from .group_sequential import Boundary

__all__ = ["fdr_comparison_svg", "alpha_spending_svg"]

_INK = "#111827"
_MUTED = "#6b7280"
_GRID = "#e5e7eb"

_SERIES_COLOURS = {
    "raw": "#9ca3af",
    "bonferroni": "#b91c1c",
    "holm": "#d97706",
    "bh": "#1d4ed8",
    "by": "#047857",
    "of": "#1d4ed8",
    "pocock": "#b45309",
    "hsd": "#7c3aed",
}


def _n(x: float) -> str:
    """Fixed two-decimal coordinate formatting (the only float serialisation)."""
    if x != x:
        x = 0.0
    out = f"{x:.2f}"
    return "0.00" if out == "-0.00" else out


def _text(
    x: float,
    y: float,
    s: str,
    size: int = 12,
    anchor: str = "start",
    weight: str = "normal",
    fill: str = _INK,
    rotate: float | None = None,
) -> str:
    extra = f' transform="rotate({_n(rotate)} {_n(x)} {_n(y)})"' if rotate else ""
    return (
        f'<text x="{_n(x)}" y="{_n(y)}" font-family="Helvetica, Arial, sans-serif" '
        f'font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}"{extra}>{s}</text>'
    )


def _line(
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    stroke: str,
    width: float = 1.0,
    dash: str | None = None,
    opacity: float = 1.0,
) -> str:
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    return (
        f'<line x1="{_n(x1)}" y1="{_n(y1)}" x2="{_n(x2)}" y2="{_n(y2)}" '
        f'stroke="{stroke}" stroke-width="{_n(width)}"{dash_attr} '
        f'stroke-opacity="{_n(opacity)}" stroke-linecap="round"/>'
    )


def _circle(cx: float, cy: float, r: float, fill: str, stroke: str = "#ffffff") -> str:
    return (
        f'<circle cx="{_n(cx)}" cy="{_n(cy)}" r="{_n(r)}" fill="{fill}" '
        f'stroke="{stroke}" stroke-width="1.50"/>'
    )


def _axis(
    x0: float, y0: float, x1: float, y1: float, title: str | None = None
) -> list[str]:
    out = [
        _line(x0, y0, x1, y0, _INK, 1.2),
        _line(x0, y0, x0, y1, _INK, 1.2),
    ]
    if title:
        out.append(_text((x0 + x1) / 2.0, y0 + 46.0, title, 12, "middle"))
    return out


def _nice_ticks(lo: float, hi: float, target: int = 5) -> list[float]:
    span = hi - lo
    if span <= 0:
        return [lo]
    raw = span / max(1, target)
    mag = 10 ** math.floor(math.log10(raw))
    for step in (1.0, 2.0, 2.5, 5.0, 10.0):
        if step * mag >= raw:
            step = step * mag
            break
    else:  # pragma: no cover - defensive
        step = 10.0 * mag
    start = math.ceil(lo / step) * step
    ticks = []
    v = start
    while v <= hi + 1e-9:
        ticks.append(round(v, 10))
        v += step
    return ticks


def _header(width: int, height: int, title: str, subtitle: str, desc: str) -> list[str]:
    return [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="t d">',
        f"<title id=\"t\">{title}</title>",
        f"<desc id=\"d\">{desc}</desc>",
        f'<rect x="0" y="0" width="{width}" height="{height}" fill="#ffffff"/>',
        _text(36, 38, title, 19, "start", "bold"),
        _text(36, 60, subtitle, 12, "start", "normal", _MUTED),
    ]


def fdr_comparison_svg(
    labels: Sequence[str],
    pvals: Sequence[float],
    adjusted: dict[str, Sequence[float]],
    alpha: float = 0.05,
    width: int = 940,
    height: int = 560,
    title: str = "Adjusted p-values for 20 synthetic biomarker tests",
    subtitle: str = "ranked raw p-values | alpha = 0.05 | synthetic_demo_only",
) -> str:
    """Curve comparison: raw p versus Bonferroni, Holm, BH and BY."""
    m = len(pvals)
    order = sorted(range(m), key=lambda i: (pvals[i], i))
    rank = {idx: r + 1 for r, idx in enumerate(order)}

    series_spec = [
        ("raw", "Raw p"),
        ("bonferroni", "Bonferroni (FWER)"),
        ("holm", "Holm (FWER)"),
        ("bh", "BH (FDR)"),
        ("by", "BY (FDR)"),
    ]
    present = [
        (k, lab, _SERIES_COLOURS[k]) for k, lab in series_spec if k == "raw" or k in adjusted
    ]

    left, right, top, bottom = 86.0, 34.0, 118.0, 96.0
    x0, x1 = left, width - right
    y0, y1 = height - bottom, top

    def sx(r: int) -> float:
        return x0 + (x1 - x0) * (r - 1) / max(1, m - 1)

    def sy(v: float) -> float:
        return y0 - (y0 - y1) * min(1.0, max(0.0, v))

    out = _header(
        width,
        height,
        title,
        subtitle,
        "Line chart comparing raw and adjusted p-values sorted by rank.",
    )

    # grid + y axis
    for tick in _nice_ticks(0.0, 1.0, 5):
        y = sy(tick)
        out.append(_line(x0, y, x1, y, _GRID, 1.0))
        out.append(_text(x0 - 10, y + 4, f"{tick:.2f}", 11, "end", "normal", _MUTED))
    # alpha threshold
    ya = sy(alpha)
    out.append(_line(x0, ya, x1, ya, "#dc2626", 1.4, "6 5"))
    out.append(_text(x1 - 4, ya - 8, f"alpha = {alpha:g}", 11, "end", "normal", "#dc2626"))

    out.extend(_axis(x0, y0, x1, y1, "Rank of the raw p-value (1 = smallest)"))
    out.append(_text(24, (y0 + y1) / 2, "adjusted p-value", 12, "middle", rotate=-90))
    # x ticks
    step = max(1, m // 10)
    for r in range(1, m + 1, step):
        out.append(_text(sx(r), y0 + 18, str(r), 11, "middle", "normal", _MUTED))

    for key, label, colour in present:
        values = [pvals[i] for i in order] if key == "raw" else [adjusted[key][i] for i in order]
        pts = [(sx(r + 1), sy(v)) for r, v in enumerate(values)]
        if len(pts) > 1:
            path = " ".join(f"{'M' if i == 0 else 'L'}{_n(x)},{_n(y)}" for i, (x, y) in enumerate(pts))
            out.append(
                f'<path d="{path}" fill="none" stroke="{colour}" stroke-width="2.4" '
                'stroke-linejoin="round"/>'
            )
        for x, y in pts:
            out.append(_circle(x, y, 3.2, colour))

    # legend
    legend_y = height - 18
    lx = x0
    for key, label, colour in present:
        out.append(_line(lx, legend_y - 4, lx + 22, legend_y - 4, colour, 2.6))
        out.append(_circle(lx + 11, legend_y - 4, 3.0, colour))
        out.append(_text(lx + 28, legend_y, label, 11))
        lx += 34 + 7.2 * len(label)

    out.append(
        _text(x1, height - 10, "clinical-multiple-testing-fdr-cli", 9, "end", "normal", _MUTED)
    )
    out.append("</svg>")
    return "\n".join(out) + "\n"


def alpha_spending_svg(
    designs: Sequence[tuple[str, str, Sequence[Boundary]]],
    alpha: float = 0.05,
    width: int = 940,
    height: int = 840,
    title: str = "Lan-DeMets alpha-spending boundaries (4 interim looks)",
    subtitle: str = "O'Brien-Fleming vs Pocock vs Hwang-Shih-DeCani (gamma = -2) | two-sided alpha = 0.05",
) -> str:
    """Dual panel: critical Z by look (top), cumulative alpha spent (bottom)."""
    looks = [b.t for b in designs[0][2]]
    left, right = 92.0, 74.0
    x0, x1 = left, width - right

    top_a, bot_a = 112.0, 386.0
    top_b, bot_b = 492.0, 726.0

    def sx(t: float) -> float:
        lo, hi = looks[0], looks[-1]
        if hi == lo:
            return 0.5 * (x0 + x1)
        return x0 + (x1 - x0) * (t - lo) / (hi - lo)

    z_values = [b.z for _, _, bs in designs for b in bs]
    z_lo = math.floor((min(z_values) - 0.15) * 2.0) / 2.0
    z_hi = math.ceil((max(z_values) + 0.15) * 2.0) / 2.0

    def sy_z(z: float) -> float:
        return bot_a - (bot_a - top_a) * (z - z_lo) / (z_hi - z_lo)

    def sy_a(a: float) -> float:
        return bot_b - (bot_b - top_b) * a / alpha

    out = _header(
        width,
        height,
        title,
        subtitle,
        "Two stacked panels: critical Z values and cumulative alpha spent at each look.",
    )

    # ---- top panel: critical values ---------------------------------------
    out.append(_text(x0, top_a - 20, "Critical Z (two-sided)", 13, "start", "bold"))
    for tick in _nice_ticks(z_lo, z_hi, 4):
        y = sy_z(tick)
        out.append(_line(x0, y, x1, y, _GRID, 1.0))
        out.append(_text(x0 - 12, y + 4, f"{tick:g}", 11, "end", "normal", _MUTED))
    out.extend(_axis(x0, bot_a, x1, top_a))
    out.append(_text(26, (bot_a + top_a) / 2, "critical value z", 12, "middle", rotate=-90))

    # ---- bottom panel: cumulative alpha -----------------------------------
    out.append(_text(x0, top_b - 20, "Cumulative alpha spent", 13, "start", "bold"))
    for tick in _nice_ticks(0.0, alpha, 5):
        y = sy_a(tick)
        out.append(_line(x0, y, x1, y, _GRID, 1.0))
        out.append(_text(x0 - 12, y + 4, f"{tick:g}", 11, "end", "normal", _MUTED))
    out.extend(_axis(x0, bot_b, x1, top_b, "Information fraction t"))
    out.append(_text(26, (bot_b + top_b) / 2, "cumulative alpha", 12, "middle", rotate=-90))

    for family, _label, bounds in designs:
        colour = _SERIES_COLOURS.get(family, _MUTED)
        zpts = [(sx(b.t), sy_z(b.z)) for b in bounds]
        apts = [(sx(b.t), sy_a(b.cum_alpha)) for b in bounds]
        for pts in (zpts, apts):
            path = " ".join(
                f"{'M' if i == 0 else 'L'}{_n(x)},{_n(y)}" for i, (x, y) in enumerate(pts)
            )
            out.append(
                f'<path d="{path}" fill="none" stroke="{colour}" stroke-width="2.6" '
                'stroke-linejoin="round"/>'
            )
            for x, y in pts:
                out.append(_circle(x, y, 4.2, colour))

    # ---- data labels, with a deterministic collision guard ----------------
    for panel, pts_of, lo, hi in (
        (0, lambda bs: [(sx(b.t), sy_z(b.z), f"{b.z:.2f}") for b in bs], top_a, bot_a),
        (1, lambda bs: [(sx(b.t), sy_a(b.cum_alpha), f"{b.cum_alpha:.4f}") for b in bs], top_b, bot_b),
    ):
        for k in range(len(looks)):
            placed: list[float] = []
            last_point = k == len(looks) - 1
            for family, _label, bounds in designs:
                x, y, text = pts_of(bounds)[k]
                anchor = "end" if last_point else ("start" if k == 0 else "middle")
                tx = x + 8.0 if anchor == "start" else (x + 4.0 if anchor == "end" else x)
                cand = [y - 13.0, y + 20.0]
                ly = None
                for c in cand:
                    if all(abs(c - p) >= 15.0 for p in placed) and lo + 8.0 <= c <= hi - 8.0:
                        ly = c
                        break
                if ly is None:
                    continue
                placed.append(ly)
                colour = _SERIES_COLOURS.get(family, _MUTED)
                out.append(_text(tx, ly, text, 10, anchor, "bold", colour))

    # x ticks on both panels
    for t in looks:
        label = f"{t:g}"
        for yaxis in (bot_a, bot_b):
            out.append(_text(sx(t), yaxis + 22, label, 11, "middle", "normal", _MUTED))

    # legend
    legend_y = height - 26
    lx = x0
    for family, label, _ in designs:
        colour = _SERIES_COLOURS.get(family, _MUTED)
        out.append(_line(lx, legend_y - 4, lx + 22, legend_y - 4, colour, 2.6))
        out.append(_circle(lx + 11, legend_y - 4, 3.4, colour))
        out.append(_text(lx + 28, legend_y, label, 11))
        lx += 40 + 6.6 * len(label)

    out.append(
        _text(x1, height - 8, "clinical-multiple-testing-fdr-cli", 9, "end", "normal", _MUTED)
    )
    out.append("</svg>")
    return "\n".join(out) + "\n"
