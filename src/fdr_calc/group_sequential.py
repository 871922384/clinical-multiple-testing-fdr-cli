"""Lan-DeMets alpha spending and exact group-sequential stopping boundaries.

Two pieces live here:

``spending``
    The Lan-DeMets (1983) alpha-spending functions, in their two-sided form:

    * O'Brien-Fleming: ``a*(t) = 2 - 2 Phi(z_{1-a/4} / sqrt(t))``
    * Pocock:          ``a*(t) = a * ln(1 + (e - 1) t)``
    * Hwang-Shih-DeCani: ``a*(t) = a * (1 - exp(-g t)) / (1 - exp(-g))``,
      with the limit ``a * t`` at ``g = 0``.

    The O'Brien-Fleming entry needs a word of explanation.  A two-sided design
    at level ``a`` splits its budget between the two tails, so each side spends
    ``a/2``.  Writing the per-side budget ``a_s = a/2``, the spending applied to
    that budget is ``2 - 2 Phi(z_{1 - a_s/2} / sqrt(t))``, and the cumulative
    **two-sided** type I error is twice that value.  This is the convention used
    by ``gsDesign``'s ``sfLDOF`` and it is what reproduces the classical
    O'Brien-Fleming table (4.333, 2.963, 2.359, 2.014 at t = .25, .50, .75, 1).
    Using ``z_{1-a/2}`` directly instead would spend ~6x more alpha at the first
    look and give 3.92, which is *not* the O'Brien-Fleming design.

``solve_boundaries``
    Armitage-McPherson-Rowe (1969) recursion with independent increments
    (canonical Brownian motion): the sub-density of ``Z_k`` given no earlier
    crossing is propagated by convolution, and each critical value is found by
    bisection so that the cumulative crossing probability equals the spending
    exactly.  The integration is Gauss-Legendre quadrature on panels of a cubic
    Hermite interpolant; no third-party numerical libraries are involved.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

from .stats_math import SQRT2PI, norm_cdf, norm_ppf, norm_sf, two_sided_p

__all__ = [
    "FAMILIES",
    "Boundary",
    "spending",
    "solve_boundaries",
    "crossing_probability",
]

FAMILIES: tuple[str, ...] = ("of", "pocock", "hsd")

# 8-point Gauss-Legendre rule on [-1, 1] (Abramowitz & Stegun 25.4.29).
_GL_X = (
    -0.9602898564975363,
    -0.7966664774136267,
    -0.5255324099163290,
    -0.1834346424956498,
    0.1834346424956498,
    0.5255324099163290,
    0.7966664774136267,
    0.9602898564975363,
)
_GL_W = (
    0.1012285362903763,
    0.2223810344533745,
    0.3137066458778873,
    0.3626837833783620,
    0.3626837833783620,
    0.3137066458778873,
    0.2223810344533745,
    0.1012285362903763,
)

_GRID_STEP = 0.01       # sub-density grid spacing
_CONV_PANELS = 32       # panels for the convolution integral
_TAIL_PANELS = 64       # panels for the crossing-probability integral


def _panels(lo: float, hi: float, npanel: int) -> tuple[list[float], list[float]]:
    """Composite Gauss-Legendre nodes/weights on [lo, hi]."""
    width = (hi - lo) / npanel
    half = 0.5 * width
    nodes: list[float] = []
    weights: list[float] = []
    for p in range(npanel):
        centre = lo + width * (p + 0.5)
        for x, w in zip(_GL_X, _GL_W):
            nodes.append(centre + x * half)
            weights.append(w * half)
    return nodes, weights


class _SubDensity:
    """Sub-density of Z_k on [-c_k, c_k], cubic Hermite on a uniform grid."""

    __slots__ = ("xs", "ys", "h", "n", "lo", "hi")

    def __init__(self, xs: list[float], ys: list[float]) -> None:
        self.xs = xs
        self.ys = ys
        self.n = len(xs)
        self.lo = xs[0]
        self.hi = xs[-1]
        self.h = (self.hi - self.lo) / (self.n - 1) if self.n > 1 else 1.0

    def __call__(self, x: float) -> float:
        if x <= self.lo or x >= self.hi:
            return 0.0
        h = self.h
        i = int((x - self.lo) / h)
        if i >= self.n - 1:
            i = self.n - 2
        t = (x - self.xs[i]) / h
        ys = self.ys
        n = self.n
        y0 = ys[i]
        y1 = ys[i + 1]
        # fourth-order central differences for the endpoint slopes
        ym2 = ys[i - 2] if i >= 2 else y0
        ym1 = ys[i - 1] if i >= 1 else y0
        yp1 = ys[i + 2] if i + 2 < n else y1
        yp2 = ys[i + 3] if i + 3 < n else y1
        m0 = (-yp2 + 8.0 * yp1 - 8.0 * ym1 + ym2) / 12.0
        m1 = (-(ys[i + 3] if i + 3 < n else y1)
              + 8.0 * yp1
              - 8.0 * y0
              + ym1) / 12.0
        t2 = t * t
        t3 = t2 * t
        return (
            (2.0 * t3 - 3.0 * t2 + 1.0) * y0
            + (t3 - 2.0 * t2 + t) * m0
            + (-2.0 * t3 + 3.0 * t2) * y1
            + (t3 - t2) * m1
        )


def _first_density(c1: float, step: float = _GRID_STEP) -> _SubDensity:
    m = max(2, int(math.ceil(2.0 * c1 / step)))
    xs = [-c1 + 2.0 * c1 * i / m for i in range(m + 1)]
    ys = [math.exp(-0.5 * z * z) / SQRT2PI for z in xs]
    return _SubDensity(xs, ys)


def _convolve(
    prev: _SubDensity,
    a: float,
    rho: float,
    sd: float,
    c: float,
    step: float = _GRID_STEP,
) -> _SubDensity:
    """Sub-density of Z_k from the sub-density of Z_{k-1} (eq. 2.4 of J&T)."""
    m = max(2, int(math.ceil(2.0 * c / step)))
    zs = [-c + 2.0 * c * i / m for i in range(m + 1)]
    us, ws = _panels(-a, a, _CONV_PANELS)
    fu = [prev(u) for u in us]
    inv = 1.0 / sd
    scale = inv / SQRT2PI
    ys: list[float] = []
    for z in zs:
        acc = 0.0
        for u, w, f in zip(us, ws, fu):
            d = (z - rho * u) * inv
            acc += w * f * math.exp(-0.5 * d * d)
        ys.append(acc * scale)
    return _SubDensity(zs, ys)


def _cross_prob(
    prev: _SubDensity, a: float, rho: float, sd: float, c: float
) -> float:
    """P(first crossing at this look), given continuation through the last one."""
    if c <= 0.0:
        return 1.0
    us, ws = _panels(-a, a, _TAIL_PANELS)
    inv = 1.0 / sd
    acc = 0.0
    for u, w in zip(us, ws):
        f = prev(u)
        if f == 0.0:
            continue
        acc += w * f * (norm_cdf((-c - rho * u) * inv) + norm_sf((c - rho * u) * inv))
    return acc


def spending(t: float, family: str = "of", alpha: float = 0.05, gamma: float = -4.0) -> float:
    """Cumulative two-sided alpha spent by information fraction ``t``.

    ``spending(1) == alpha`` for every family, so the recursion in
    :func:`solve_boundaries` ends with a total type I error of exactly ``alpha``.
    """
    if not 0.0 <= t <= 1.0:
        raise ValueError(f"information fraction must lie in [0, 1], got {t!r}")
    if not 0.0 < alpha < 1.0:
        raise ValueError(f"alpha must lie in (0, 1), got {alpha!r}")
    if t == 0.0:
        return 0.0
    fam = family.strip().lower()
    if fam in ("obrien-fleming", "obrienfleming", "o'brien-fleming"):
        fam = "of"
    if fam == "of":
        alpha_side = 0.5 * alpha
        z = norm_ppf(1.0 - 0.5 * alpha_side)
        return min(alpha, 2.0 * (2.0 - 2.0 * norm_cdf(z / math.sqrt(t))))
    if fam == "pocock":
        return min(alpha, alpha * math.log(1.0 + (math.e - 1.0) * t))
    if fam == "hsd":
        if gamma == 0.0:
            return min(alpha, alpha * t)
        denom = 1.0 - math.exp(-gamma)
        if denom == 0.0:  # pragma: no cover - only reachable for |gamma| -> inf
            return min(alpha, alpha * t)
        return min(alpha, alpha * (1.0 - math.exp(-gamma * t)) / denom)
    raise ValueError(f"unknown spending family {family!r}; choose from {', '.join(FAMILIES)}")


@dataclass(frozen=True)
class Boundary:
    """One interim look of a group-sequential design."""

    look: int
    t: float
    cum_alpha: float
    delta_alpha: float
    z: float
    p_nominal: float

    def as_dict(self) -> dict[str, float | int]:
        return {
            "look": self.look,
            "t": self.t,
            "cum_alpha": self.cum_alpha,
            "delta_alpha": self.delta_alpha,
            "z": self.z,
            "p_nominal": self.p_nominal,
        }


def _solve_once(target: float, lo: float = 0.0, hi: float = 12.0) -> float:
    """Bisection for a critical value in [0, 12]; 200 halvings is ~1e-14."""
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if 2.0 * norm_sf(mid) > target:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-13:
            break
    return 0.5 * (lo + hi)


def solve_boundaries(
    looks: Sequence[float],
    family: str = "of",
    alpha: float = 0.05,
    gamma: float = -4.0,
) -> list[Boundary]:
    """Critical values for an arbitrary information-fraction schedule.

    ``looks`` must be increasing and end at 1.0 for the full alpha to be spent.
    Each critical value satisfies
    ``P(|Z_1| < c_1, ..., |Z_{k-1}| < c_{k-1}, |Z_k| >= c_k)`` summing to
    ``spending(t_k)``, so the cumulative type I error at look *k* equals the
    spending function by construction.
    """
    ts = [float(x) for x in looks]
    if not ts:
        raise ValueError("at least one interim look is required")
    if any(b <= a for a, b in zip(ts, ts[1:])):
        raise ValueError("information fractions must be strictly increasing")
    if ts[0] <= 0.0 or ts[-1] > 1.0:
        raise ValueError("information fractions must lie in (0, 1]")

    target0 = spending(ts[0], family, alpha, gamma)
    c1 = _solve_once(target0)
    prev = _first_density(c1)
    out = [
        Boundary(
            look=1,
            t=ts[0],
            cum_alpha=target0,
            delta_alpha=target0,
            z=c1,
            p_nominal=two_sided_p(c1),
        )
    ]
    spent = target0

    for k in range(1, len(ts)):
        t_prev, t_k = ts[k - 1], ts[k]
        rho = math.sqrt(t_prev / t_k)
        sd = math.sqrt(1.0 - t_prev / t_k)
        a = out[-1].z
        target = spending(t_k, family, alpha, gamma)

        base = spent

        def total(c: float, _base: float = base, _a: float = a, _rho: float = rho,
                  _sd: float = sd) -> float:
            return _base + _cross_prob(prev, _a, _rho, _sd, c)

        lo, hi = 0.0, 12.0
        if total(hi) > target:      # boundary must fall outside the bracket
            hi = 40.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if total(mid) > target:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-13:
                break
        c = 0.5 * (lo + hi)
        inc = total(c) - base
        spent = base + inc
        out.append(
            Boundary(
                look=k + 1,
                t=t_k,
                cum_alpha=spent,
                delta_alpha=inc,
                z=c,
                p_nominal=two_sided_p(c),
            )
        )
        prev = _convolve(prev, a, rho, sd, c)

    return out


def crossing_probability(bounds: Sequence[float], looks: Sequence[float]) -> float:
    """Cumulative two-sided crossing probability for a given boundary vector.

    Used by the test-suite (and by the R cross-check) to confirm that a
    published boundary really has the advertised type I error.
    """
    ts = [float(x) for x in looks]
    bs = [float(x) for x in bounds]
    if len(ts) != len(bs):
        raise ValueError("bounds and looks must have the same length")
    total = 2.0 * norm_sf(bs[0])
    prev = _first_density(bs[0])
    for k in range(1, len(ts)):
        rho = math.sqrt(ts[k - 1] / ts[k])
        sd = math.sqrt(1.0 - ts[k - 1] / ts[k])
        total += _cross_prob(prev, bs[k - 1], rho, sd, bs[k])
        prev = _convolve(prev, bs[k - 1], rho, sd, bs[k])
    return total
