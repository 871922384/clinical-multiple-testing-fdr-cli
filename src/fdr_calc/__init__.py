"""clinical-multiple-testing-fdr-cli.

Zero-dependency multiple-testing correction (FWER and FDR) plus Lan-DeMets
group-sequential alpha-spending boundaries, cross-checked against R 4.6.1.
"""

from __future__ import annotations

__version__ = "1.0.0"

from .adjust import (  # noqa: F401
    METHODS,
    adjust,
    adjust_one,
    benjamini_hochberg,
    benjamini_yekutieli,
    bonferroni,
    hochberg,
    holm,
    hommel,
    sidak,
    storey_pi0,
    storey_qvalues,
)
from .group_sequential import (  # noqa: F401
    FAMILIES,
    Boundary,
    crossing_probability,
    solve_boundaries,
    spending,
)
from .stats_math import norm_cdf, norm_pdf, norm_ppf, two_sided_p  # noqa: F401

__all__ = [
    "__version__",
    "METHODS",
    "FAMILIES",
    "Boundary",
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
    "spending",
    "solve_boundaries",
    "crossing_probability",
    "norm_cdf",
    "norm_pdf",
    "norm_ppf",
    "two_sided_p",
]
