"""Normal-distribution primitives built only on :mod:`math` (no third-party wheels).

The quantile function is Wichura's AS241 / PPND16 rational approximation
(*Algorithm AS 241: The Percentage Points of the Normal Distribution*, 1988).
It is accurate to roughly 1e-15 relative error across the whole representable
range, which is what lets the multiple-testing and alpha-spending code agree
with R to the last few ulps.

The CDF is evaluated through :func:`math.erfc` so that far-tail probabilities
keep their relative precision: ``P(Z > 6)`` is ~1e-9 and must not be computed
as ``1 - cdf``.
"""

from __future__ import annotations

import math

__all__ = [
    "SQRT2",
    "SQRT2PI",
    "norm_pdf",
    "norm_cdf",
    "norm_sf",
    "norm_ppf",
    "two_sided_p",
    "z_from_two_sided_p",
]

SQRT2 = math.sqrt(2.0)
SQRT2PI = math.sqrt(2.0 * math.pi)

# --- AS241 coefficients -----------------------------------------------------
# Central region, |p - 0.5| <= 0.425
_A = (
    3.3871328727963666080,
    1.3314166789178437745e2,
    1.9715909503065514427e3,
    1.3731693765509461125e4,
    4.5921953931549871457e4,
    6.7265770927008700853e4,
    3.3430575583588128105e4,
    2.5090809287301226727e3,
)
_B = (
    1.0,
    4.2313330701600911252e1,
    6.8718700749205790830e2,
    5.3941960214247511077e3,
    2.1213794301586595867e4,
    3.9307895800092710610e4,
    2.8729085735721942674e4,
    5.2264952788528545610e3,
)
# Intermediate region, 5.0 >= sqrt(-log(min(p, 1-p))) >= 1.6
_C = (
    1.42343711074968357734,
    4.63033784615654529590,
    5.76949722146069140550,
    3.64784832476320460504,
    1.27045825245236838258,
    2.41780725177450611770e-1,
    2.27238449892691845833e-2,
    7.74545014278341407640e-4,
)
_D = (
    1.0,
    2.05319162663775882187,
    1.67638483018380384940,
    6.89767334985100004550e-1,
    1.48103976427480074590e-1,
    1.51986665636164571966e-2,
    5.47593808499534494600e-4,
    1.05075007164441684324e-9,
)
# Far-tail region, sqrt(-log(min(p, 1-p))) > 5.0
_E = (
    6.65790464350110377720,
    5.46378491116411436990,
    1.78482653991729133580,
    2.96560571828504891230e-1,
    2.65321895265761230930e-2,
    1.24266094738807843860e-3,
    2.71155556874348757815e-5,
    2.01033439929228813265e-7,
)
_F = (
    1.0,
    5.99832206555887937690e-1,
    1.36929880922735805310e-1,
    1.48753612908506148525e-2,
    7.86869131145613259100e-4,
    1.84631831751005468180e-5,
    1.42151175831644588870e-7,
    2.04426310338993978564e-15,
)


def _poly(coeffs: tuple[float, ...], x: float) -> float:
    """Evaluate a polynomial with coefficients in ascending order (Horner)."""
    acc = coeffs[-1]
    for c in reversed(coeffs[:-1]):
        acc = acc * x + c
    return acc


def norm_pdf(x: float) -> float:
    """Standard normal density."""
    return math.exp(-0.5 * x * x) / SQRT2PI


def norm_cdf(x: float) -> float:
    """Standard normal CDF, ``P(Z <= x)``."""
    return 0.5 * math.erfc(-x / SQRT2)


def norm_sf(x: float) -> float:
    """Upper tail probability ``P(Z > x)`` without cancellation."""
    return 0.5 * math.erfc(x / SQRT2)


def norm_ppf(p: float) -> float:
    """Inverse standard normal CDF (Wichura AS241, PPND16)."""
    if not 0.0 <= p <= 1.0:
        raise ValueError(f"p must lie in [0, 1], got {p!r}")
    if p == 0.0:
        return -math.inf
    if p == 1.0:
        return math.inf

    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly(_A, r) / _poly(_B, r)

    r = p if q < 0.0 else 1.0 - p
    r = math.sqrt(-math.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly(_C, r) / _poly(_D, r)
    else:
        r -= 5.0
        val = _poly(_E, r) / _poly(_F, r)
    return -val if q < 0.0 else val


def two_sided_p(z: float) -> float:
    """Two-sided p-value for a standard normal test statistic."""
    return math.erfc(abs(z) / SQRT2)


def z_from_two_sided_p(p: float) -> float:
    """Critical value whose two-sided tail probability equals ``p``."""
    if not 0.0 < p <= 1.0:
        raise ValueError(f"p must lie in (0, 1], got {p!r}")
    return -norm_ppf(p / 2.0)
