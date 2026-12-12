"""Multiple-testing corrections that mirror ``stats::p.adjust()`` in R.

Every step-down / step-up method reproduces the arithmetic that R performs, in
the same order, so the returned doubles agree with R 4.6.1 to the last bit
(see ``examples/r_fdr_cross_check.R`` and ``tests/test_fdr_calc.py``).

Methods
-------
``bonferroni``  FWER, single-step, ``min(1, n p)``
``holm``        FWER, step-down, ``max`` over ``(n - i + 1) p_(i)``
``hochberg``    FWER, step-up, ``min`` over ``(n - i + 1) p_(i)``
``hommel``      FWER, closed-testing shortcut (Hommel 1988)
``sidak``       FWER under independence, ``1 - (1 - p)^n``
``bh``/``fdr``  Benjamini-Hochberg step-up FDR
``by``          Benjamini-Yekutieli FDR under arbitrary dependence

``storey_qvalues`` adds the Storey (2002) pi0/q-value estimator used for
high-throughput biomarker and omics panels.
"""

from __future__ import annotations

import math
from typing import Iterable, Sequence

from .stats_math import norm_ppf  # noqa: F401  (re-exported convenience)

__all__ = [
    "METHODS",
    "adjust",
    "adjust_one",
    "bonferroni",
    "holm",
    "hochberg",
    "hommel",
    "sidak",
    "benjamini_hochberg",
    "benjamini_yekutieli",
    "storey_pi0",
    "storey_qvalues",
]

METHODS: tuple[str, ...] = (
    "bonferroni",
    "holm",
    "hochberg",
    "hommel",
    "sidak",
    "bh",
    "by",
)

_ALIASES = {"fdr": "bh", "benjamini-hochberg": "bh", "benjamini_yekutieli": "by"}


def _check(pvals: Sequence[float]) -> list[float]:
    out = []
    for i, p in enumerate(pvals):
        try:
            v = float(p)
        except (TypeError, ValueError) as exc:  # pragma: no cover - defensive
            raise ValueError(f"p-value at index {i} is not numeric: {p!r}") from exc
        if v != v:
            raise ValueError(f"p-value at index {i} is NaN")
        if v < 0.0 or v > 1.0:
            raise ValueError(f"p-value at index {i} is outside [0, 1]: {v!r}")
        out.append(v)
    return out


def _order_asc(p: Sequence[float]) -> list[int]:
    # R: order(p) -- ascending, ties keep the original row order.
    return sorted(range(len(p)), key=lambda i: (p[i], i))


def _order_desc(p: Sequence[float]) -> list[int]:
    # R: order(p, decreasing = TRUE) -- ties keep the original row order.
    return sorted(range(len(p)), key=lambda i: (-p[i], i))


def _invert(perm: Sequence[int]) -> list[int]:
    inv = [0] * len(perm)
    for pos, idx in enumerate(perm):
        inv[idx] = pos
    return inv


def _cummax(xs: Sequence[float]) -> list[float]:
    out, best = [], -math.inf
    for x in xs:
        if x > best:
            best = x
        out.append(best)
    return out


def _cummin(xs: Sequence[float]) -> list[float]:
    out, best = [], math.inf
    for x in xs:
        if x < best:
            best = x
        out.append(best)
    return out


def bonferroni(pvals: Sequence[float], n: int | None = None) -> list[float]:
    p = _check(pvals)
    m = len(p) if n is None else int(n)
    return [min(1.0, m * x) for x in p]


def holm(pvals: Sequence[float], n: int | None = None) -> list[float]:
    p = _check(pvals)
    m = len(p) if n is None else int(n)
    lp = len(p)
    if lp == 0:
        return []
    order = _order_asc(p)
    scaled = [(m + 1 - (i + 1)) * p[order[i]] for i in range(lp)]
    adj_sorted = [min(1.0, x) for x in _cummax(scaled)]
    inv = _invert(order)
    return [adj_sorted[inv[i]] for i in range(lp)]


def hochberg(pvals: Sequence[float], n: int | None = None) -> list[float]:
    p = _check(pvals)
    m = len(p) if n is None else int(n)
    lp = len(p)
    if lp == 0:
        return []
    order = _order_desc(p)
    # R: i <- lp:1  => i[0] = lp, factor (n + 1 - i)
    scaled = [(m + 1 - (lp - i)) * p[order[i]] for i in range(lp)]
    adj_sorted = [min(1.0, x) for x in _cummin(scaled)]
    inv = _invert(order)
    return [adj_sorted[inv[i]] for i in range(lp)]


def hommel(pvals: Sequence[float], n: int | None = None) -> list[float]:
    """Hommel (1988) closed-testing shortcut, transcribed from R.

    R special-cases ``n == 2`` to Hochberg and pads ``p`` with ones when the
    user supplies ``n > length(p)``; both behaviours are kept so that the
    numbers line up exactly.
    """
    p = _check(pvals)
    m = len(p) if n is None else int(n)
    lp = len(p)
    if lp == 0:
        return []
    if m <= 1:
        return [min(1.0, m * x) for x in p]
    if m == 2:
        return hochberg(p, m)

    padded = list(p) if m <= lp else list(p) + [1.0] * (m - lp)
    k = len(padded)
    order = _order_asc(padded)
    ps = [padded[i] for i in order]
    inv = _invert(order)

    base = min(m * ps[j] / (j + 1) for j in range(k))
    q = [base] * k
    pa = [base] * k

    for j in range(k - 1, 1, -1):
        head = k - j + 1               # length of ij
        q1 = min(j * ps[k - j + 1 + s] / (s + 2) for s in range(j - 1))
        for i in range(head):
            q[i] = min(j * ps[i], q1)
        for i in range(head, k):
            q[i] = q[k - j]
        pa = [pa[i] if pa[i] > q[i] else q[i] for i in range(k)]

    adj_sorted = [pa[i] if pa[i] > ps[i] else ps[i] for i in range(k)]
    res = [adj_sorted[inv[i]] for i in range(k)]
    return res[:lp]


def sidak(pvals: Sequence[float], n: int | None = None) -> list[float]:
    """Sidak FWER under independence: ``1 - (1 - p)^n``.

    R 4.6.1 no longer ships ``method = "sidak"`` (it was removed from
    ``p.adjust.methods``), so this is verified against the closed form and
    against the historical R expression ``-expm1(n * log1p(-p))``.
    """
    p = _check(pvals)
    m = len(p) if n is None else int(n)
    out = []
    for x in p:
        if x >= 1.0:
            out.append(1.0)
        else:
            out.append(min(1.0, -math.expm1(m * math.log1p(-x))))
    return out


def benjamini_hochberg(pvals: Sequence[float], n: int | None = None) -> list[float]:
    p = _check(pvals)
    m = len(p) if n is None else int(n)
    lp = len(p)
    if lp == 0:
        return []
    order = _order_desc(p)
    scaled = [(m / float(lp - i)) * p[order[i]] for i in range(lp)]
    adj_sorted = [min(1.0, x) for x in _cummin(scaled)]
    inv = _invert(order)
    return [adj_sorted[inv[i]] for i in range(lp)]


def benjamini_yekutieli(pvals: Sequence[float], n: int | None = None) -> list[float]:
    p = _check(pvals)
    m = len(p) if n is None else int(n)
    lp = len(p)
    if lp == 0:
        return []
    harmonic = sum(1.0 / float(k) for k in range(1, m + 1))
    order = _order_desc(p)
    scaled = [(harmonic * m / float(lp - i)) * p[order[i]] for i in range(lp)]
    adj_sorted = [min(1.0, x) for x in _cummin(scaled)]
    inv = _invert(order)
    return [adj_sorted[inv[i]] for i in range(lp)]


_DISPATCH = {
    "bonferroni": bonferroni,
    "holm": holm,
    "hochberg": hochberg,
    "hommel": hommel,
    "sidak": sidak,
    "bh": benjamini_hochberg,
    "by": benjamini_yekutieli,
}


def adjust_one(
    pvals: Sequence[float], method: str = "bh", n: int | None = None
) -> list[float]:
    """Adjusted p-values for a single method."""
    key = method.strip().lower()
    key = _ALIASES.get(key, key)
    if key not in _DISPATCH:
        raise ValueError(
            f"unknown method {method!r}; choose from {', '.join(METHODS)}"
        )
    return _DISPATCH[key](pvals, n)


def adjust(
    pvals: Sequence[float],
    methods: Iterable[str] = METHODS,
    n: int | None = None,
) -> dict[str, list[float]]:
    """Adjusted p-values for several methods at once."""
    return {m: adjust_one(pvals, m, n) for m in methods}


def storey_pi0(pvals: Sequence[float], lam: float = 0.5) -> float:
    """Storey's pi0 estimate ``#{p > lam} / (m (1 - lam))``, clipped to [0, 1]."""
    p = _check(pvals)
    m = len(p)
    if m == 0:
        return 1.0
    if not 0.0 <= lam < 1.0:
        raise ValueError(f"lambda must lie in [0, 1), got {lam!r}")
    above = sum(1 for x in p if x > lam)
    return min(1.0, above / (m * (1.0 - lam)))


def storey_qvalues(
    pvals: Sequence[float],
    lam: float = 0.5,
    min_tests: int = 20,
) -> tuple[list[float], float, bool]:
    """Storey q-values.

    Returns ``(qvalues, pi0, used_fallback)``.  With few tests the pi0 estimate
    is unstable (it can even be zero when no p-value exceeds ``lam``), so below
    ``min_tests`` the function falls back to Benjamini-Hochberg and reports
    ``used_fallback=True``.  ``qvalues`` are monotonised from the largest
    p-value downwards, matching the q-value definition.
    """
    p = _check(pvals)
    m = len(p)
    if m == 0:
        return [], 1.0, False

    pi0 = storey_pi0(p, lam)
    fallback = m < min_tests or pi0 <= 0.0
    if fallback:
        return benjamini_hochberg(p), pi0, True

    order = _order_desc(p)
    q_sorted = []
    running = 1.0
    for i in range(m):
        idx = order[i]
        # descending scan: position from the top is (m - i)
        rank = m - i
        val = min(1.0, pi0 * m * p[idx] / rank)
        running = min(running, val)
        q_sorted.append(running)
    inv = _invert(order)
    return [q_sorted[inv[i]] for i in range(m)], pi0, False
