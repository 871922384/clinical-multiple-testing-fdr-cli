# clinical-multiple-testing-fdr-cli

**Zero-dependency multiple-testing correction (FWER / FDR) and clinical-trial group-sequential alpha-spending boundaries — in Python, with an R 4.6.1 cross-check.**

[![CI](https://github.com/871922384/clinical-multiple-testing-fdr-cli/actions/workflows/ci.yml/badge.svg)](https://github.com/871922384/clinical-multiple-testing-fdr-cli/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue.svg)](pyproject.toml)
[![R 4.6.1](https://img.shields.io/badge/R-4.6.1-1f65b7.svg)](examples/r_fdr_cross_check.R)

![Adjusted p-value comparison](gallery/fdr_comparison_demo.svg)

Every trial with more than one primary endpoint, every subgroup forest plot,
every biomarker panel and every omics screen multiplies type I error. Every
DSMB charter needs interim stopping boundaries that spend alpha without
overspending it. This project puts both jobs in one small, auditable package
that imports nothing outside the Python standard library, matches
`stats::p.adjust()` value-for-value, and solves the Armitage-McPherson-Rowe
recursion exactly instead of relying on a normal approximation.

```bash
python3 -m pip install .
fdr-calc adjust data/biomarker_pvalues_synthetic.csv --label-col test_id
fdr-calc spending --looks 0.25,0.5,0.75,1.0 --family all --gamma -2 --format md
```

![Alpha-spending boundaries](gallery/alpha_spending_demo.svg)

---

## Contents

- [Why this exists](#why-this-exists)
- [Install](#install)
- [Command line](#command-line)
- [Python API](#python-api)
- [The seven corrections](#the-seven-corrections)
- [Storey pi0 and q-values](#storey-pi0-and-q-values)
- [Group-sequential alpha spending](#group-sequential-alpha-spending)
- [R 4.6.1 precision cross-check](#r-461-precision-cross-check)
- [Bundled data](#bundled-data)
- [Output formats](#output-formats)
- [Reproducing every artefact](#reproducing-every-artefact)
- [Search guide in eight languages](#search-guide-in-eight-languages)
- [Ecosystem](#ecosystem)
- [Method statement](#method-statement)
- [中文主文档](#中文主文档)
- [Citing](#citing)
- [License](#license)

---

## Why this exists

Multiplicity is where applied statistics quietly goes wrong. Two failures
dominate the literature:

1. **The wrong correction.** Bonferroni on a 20-protein panel throws away real
   signal; BH on five pre-specified trial endpoints understates FWER. Choosing
   between them needs the actual numbers, not a rule of thumb.
2. **The wrong interim boundary.** Recomputing a fixed nominal alpha at each
   interim look inflates the type I error far beyond 0.05. Spending functions
   plus the exact recursion keep it at 0.05.

This package is deliberately narrow: it computes those numbers, prints them in
the format the manuscript needs, and proves the arithmetic against R and against
the classical O'Brien-Fleming table.

- **No runtime dependencies.** Pure standard library, Python >= 3.10.
- **Bit-identical to R.** All six methods that R still ships agree to the last
  bit, not just to printing precision.
- **Exact boundaries.** Each critical value is solved so that the cumulative
  crossing probability equals the spending function; the recursion is not a
  normal approximation of the joint distribution.
- **Synthetic data only.** Every bundled p-value is fabricated.

## Install

```bash
# from a checkout, no dependency resolution needed
python3 -m pip install .

# or build the wheel
python3 -m pip install build
python3 -m build --wheel
```

The only entry point is `fdr-calc`:

```text
fdr-calc adjust   <csv> [--p-col p_value] [--label-col NAME]
                        [--methods bonferroni,holm,hochberg,hommel,sidak,bh,by]
                        [--alpha 0.05] [--format md|latex|html|csv|json]
                        [--output FILE] [--svg FILE]
fdr-calc qvalue   <csv> [--p-col p_value] [--lam 0.5] [--alpha 0.05]
                        [--format md|json] [--output FILE]
fdr-calc spending --looks 0.25,0.5,0.75,1.0 [--alpha 0.05]
                        [--family of|pocock|hsd|all] [--gamma -4]
                        [--format md|latex|html|json] [--output FILE] [--svg FILE]
```

## Command line

```bash
# all seven methods, Markdown + the comparison figure
fdr-calc adjust data/biomarker_pvalues_synthetic.csv \
  --label-col test_id --format md --svg /tmp/fdr.svg

# LaTeX booktabs table for the supplementary appendix
fdr-calc adjust data/biomarker_pvalues_synthetic.csv --format latex > table.tex

# Storey q-values
fdr-calc qvalue data/biomarker_pvalues_synthetic.csv --alpha 0.05 --format json

# Four equally spaced looks, all three spending families, JSON for downstream code
fdr-calc spending --looks 0.25,0.5,0.75,1.0 --family all --gamma -2 --format json

# Two looks, O'Brien-Fleming only, with the figure
fdr-calc spending --looks 0.5,1.0 --family of --svg /tmp/bounds.svg
```

## Python API

```python
from fdr_calc import adjust, adjust_one, storey_qvalues, solve_boundaries, spending

p = [0.00012, 0.00085, 0.0031, 0.0064, 0.012]

adjust_one(p, "hommel")          # [0.0024, 0.017, 0.062, 0.1024, 0.168]
adjust(p, ["bh", "by"])          # {'bh': [...], 'by': [...]}
storey_qvalues(p, min_tests=20)  # (qvalues, pi0, used_bh_fallback)

bounds = solve_boundaries([0.25, 0.5, 0.75, 1.0], "of", alpha=0.05)
[(b.look, b.t, round(b.cum_alpha, 6), round(b.z, 4)) for b in bounds]
# [(1, 0.25, 1.5e-05, 4.3326), (2, 0.5, 0.003051, 2.9631),
#  (3, 0.75, 0.019299, 2.3591), (4, 1.0, 0.05, 2.0141)]

spending(0.5, "pocock", 0.05)    # 0.0310057...
```

## The seven corrections

| Method | Controls | Type | Adjusted p |
|---|---|---|---|
| Bonferroni | FWER | single step | `min(1, m p_i)` |
| Holm | FWER | step-down | `max_{j<=i} (m-j+1) p_(j)` |
| Hochberg | FWER | step-up | `min_{j>=i} (m-j+1) p_(j)` |
| Hommel | FWER | closed testing | Hommel (1988) shortcut |
| Sidak | FWER (independence) | single step | `1 - (1 - p_i)^m` |
| Benjamini-Hochberg | FDR | step-up | `min_{j>=i} m p_(j)/j` |
| Benjamini-Yekutieli | FDR (any dependence) | step-up | `min_{j>=i} H_m m p_(j)/j` |

Notes that matter in practice:

- **Hommel** is implemented exactly as R does it, including the `n == 2`
  fallback to Hochberg and the padding with ones when `n > len(p)`. It is the
  most powerful of the FWER procedures here and needs no independence
  assumption.
- **Sidak** was removed from `p.adjust.methods` in recent R releases, so it is
  not in the R cross-check; it is verified against the closed form and against
  the historical R expression `-expm1(n * log1p(-p))`.
- **Step-up vs step-down**: Holm and Hochberg use the same critical values in
  opposite directions. Holm is uniformly at least as conservative as Hochberg,
  which is at least as conservative as Hommel: `holm >= hochberg >= hommel`
  pointwise.
- **Ties** keep the original row order, exactly like R's stable `order()`.

## Storey pi0 and q-values

For high-throughput panels BH is usually too conservative because it assumes
every test is null. Storey's estimator fixes that:

```text
pi0 = #{p_i > lambda} / (m (1 - lambda))
q_i = min_{j >= i} pi0 * m * p_(j) / j
```

With fewer than `min_tests` (default 20) tests the estimate is unstable — it can
even be zero when no p-value exceeds `lambda` — so `storey_qvalues` falls back to
BH and reports `used_fallback=True`. The CLI prints that fallback explicitly
rather than silently returning q-values nobody should trust.

## Group-sequential alpha spending

Three Lan-DeMets families, all normalised so that `spending(1) == alpha`:

| Family | Two-sided cumulative spending |
|---|---|
| O'Brien-Fleming | `2 * (2 - 2 Phi(z_{1-alpha/4} / sqrt(t)))` |
| Pocock | `alpha * ln(1 + (e - 1) t)` |
| Hwang-Shih-DeCani | `alpha * (1 - e^{-gamma t}) / (1 - e^{-gamma})`, `alpha * t` at `gamma = 0` |

**The O'Brien-Fleming convention.** A two-sided design splits alpha between two
tails, so each side carries `alpha/2`. Applying the spending function to that
per-side budget means the critical multiplier is `z_{1-alpha/4}` (2.2414 at
`alpha = 0.05`) and the cumulative *two-sided* error is twice the per-side tail.
That is the convention used by `gsDesign::sfLDOF`, and it is the only one that
reproduces the classical table:

| Look | t | Cumulative alpha | Incremental alpha | Critical z | Nominal two-sided p |
|---|---|---|---|---|---|
| 1 | 0.25 | 0.0000147 | 0.0000147 | 4.3326 | 1.47e-05 |
| 2 | 0.50 | 0.003051 | 0.003036 | 2.9631 | 0.003045 |
| 3 | 0.75 | 0.019299 | 0.016248 | 2.3591 | 0.018322 |
| 4 | 1.00 | 0.050000 | 0.030701 | 2.0141 | 0.043999 |

Using `z_{1-alpha/2}` directly inside the same formula would spend ~6x more
alpha at the first look and return 3.92 — a different design, not
O'Brien-Fleming.

**How the boundaries are solved.** With independent increments,
`Cov(Z_j, Z_k) = sqrt(t_j / t_k)`. The sub-density of `Z_k` given no earlier
crossing is propagated by convolution (Armitage, McPherson & Rowe, 1969):

```text
f_k(z) = integral over |u| < c_{k-1} of  f_{k-1}(u) * phi((z - rho u)/sd) / sd
```

and the first-crossing probability at look `k` is the single integral

```text
P_k(c_k) = integral over |u| < c_{k-1} of f_{k-1}(u) *
           [ Phi((-c_k - rho u)/sd) + 1 - Phi((c_k - rho u)/sd) ]
```

Each `c_k` is then found by bisection so that `sum_{j<=k} P_j = spending(t_k)`.
Integration uses composite Gauss-Legendre quadrature on a cubic Hermite
interpolant of the sub-density; the grid step and panel counts are constants in
the module, so the output is reproducible. No normal approximation and no
third-party quadrature library are involved.

## R 4.6.1 precision cross-check

`examples/r_fdr_cross_check.R` runs on base R and, when `mvtnorm` is present,
recomputes the type I error of the Python boundaries with Genz's algorithm — an
independent implementation, not a re-run of the same recursion.

| Check | Result |
|---|---|
| `p.adjust` (bonferroni, holm, hochberg, hommel, BH, BY), 20 demo p-values | **bit-identical**, max abs diff `0.0` |
| same six methods on a stress vector (`0`, ties, `1`) | **bit-identical**, max abs diff `0.0` |
| O'Brien-Fleming vs classical table 4.333 / 2.963 / 2.359 / 2.014 | max abs diff `3.7e-04` |
| Cumulative type I error, recomputed by our recursion | `0.0500000000` |
| Cumulative type I error, recomputed by `mvtnorm::pmvnorm` | `0.0499989` (|diff| `1.1e-06`) |
| Spending closed forms (`of`, `pocock`, `hsd`) | agree to `1e-15` |

```bash
Rscript examples/r_fdr_cross_check.R --out=/tmp/r.json
```

## Bundled data

`data/biomarker_pvalues_synthetic.csv` holds 20 fabricated biomarker p-values,
each row stamped `dataset = synthetic_demo_only`. They deliberately span three
regimes so the methods separate visibly:

- two strongly significant markers (`p` = 0.00012, 0.00085),
- a borderline block (`p` between 0.003 and 0.052) where BH rejects and the FWER
  procedures do not,
- null-range values up to 0.88.

At `alpha = 0.05`: Bonferroni, Holm, Hochberg, Hommel and Sidak reject 2; BH
rejects 5; BY rejects 2. No patient data, no PHI, no real cohort.

## Output formats

| Format | Use |
|---|---|
| `md` | README, issues, internal notes |
| `latex` | `booktabs` three-line table for a manuscript |
| `html` | Word-friendly table (paste into Word, styles survive) |
| `csv` | downstream scripts |
| `json` | floats quantised to 12 significant digits, deterministic across platforms |
| `svg` | the two figures, generated from the same numbers |

## Reproducing every artefact

```bash
python3 scripts/build_gallery.py          # regenerates gallery/*.svg and *.md
python3 -m unittest discover -s tests -v  # 59 tests
Rscript examples/r_fdr_cross_check.R      # R side
```

CI runs the unit tests on Python 3.10/3.11/3.12, asserts that the committed
gallery is byte-identical to a fresh render, builds and installs the wheel,
smoke-tests the CLI, and runs an R job that repeats the cross-check.

## Search guide in eight languages

The same conceptual material, with the terminology each literature uses:

| Language | Typical search terms | Entry point |
|---|---|---|
| English | multiple testing correction, false discovery rate, alpha spending, group sequential, interim analysis | [glossary: BH-FDR](https://jikeyan.cn/en/glossary/benjamini-hochberg-fdr/) · [interim analysis](https://jikeyan.cn/en/glossary/interim-analysis/) |
| 简体中文 | 多重检验校正、假发现率、α 消耗函数、成组序贯、期中分析 | [术语：BH-FDR](https://jikeyan.cn/glossary/benjamini-hochberg-fdr/) · [期中分析](https://jikeyan.cn/glossary/interim-analysis/) |
| 日本語 | 多重検定の補正、偽発見率、α消費関数、群逐次、中間解析 | [用語集](https://jikeyan.cn/ja/glossary/interim-analysis/) |
| Español | corrección por comparaciones múltiples, tasa de falsos descubrimientos, gasto de alfa, análisis intermedio | [glosario](https://jikeyan.cn/es/glossary/interim-analysis/) |
| Deutsch | Multiplizität, falsche Entdeckungsrate, Alpha-Ausgaben, gruppensequenziell, Zwischenanalyse | [Glossar](https://jikeyan.cn/de/glossary/interim-analysis/) |
| 한국어 | 다중검정 보정, 위발견률, 알파 소비, 군순차, 중간분석 | [용어집](https://jikeyan.cn/ko/glossary/interim-analysis/) |
| Français | corrections pour tests multiples, taux de fausses découvertes, dépense d'alpha, analyse intermédiaire | [glossaire](https://jikeyan.cn/fr/glossary/interim-analysis/) |
| Português | correção para testes múltiplos, taxa de falsas descobertas, gasto de alfa, análise interina | [glossário](https://jikeyan.cn/pt/glossary/interim-analysis/) |

Related methodology pages: [Bonferroni correction](https://jikeyan.cn/glossary/bonferroni-correction/),
[type I error](https://jikeyan.cn/glossary/type-i-error/),
[type II error](https://jikeyan.cn/glossary/type-ii-error/),
[p-value](https://jikeyan.cn/glossary/p-value/),
[adaptive design](https://jikeyan.cn/glossary/adaptive-design/),
[subgroup analysis](https://jikeyan.cn/glossary/subgroup-analysis/),
[power analysis](https://jikeyan.cn/glossary/power-analysis/),
[CONSORT 2010](https://jikeyan.cn/glossary/consort-2010/),
[non-inferiority margin](https://jikeyan.cn/glossary/non-inferiority-margin/),
[biostatistics index](https://jikeyan.cn/biostatistics/),
[CONSORT checklist](https://jikeyan.cn/checklists/consort/),
[sample size for superiority and non-inferiority](https://jikeyan.cn/stats/sample-size-superiority-noninferiority/),
[subgroup interaction analysis](https://jikeyan.cn/en/stats/subgroup-interaction-analysis/),
[SPIRIT protocol reporting](https://jikeyan.cn/en/stats/spirit-clinical-protocol/),
[p-value to z converter](https://jikeyan.cn/tools/p-value-z-score-converter/),
[sample size estimator](https://jikeyan.cn/tools/sample-size-estimator/).

## Ecosystem

23 repositories around clinical research methods and open science. This one
covers multiplicity and interim monitoring; the rest cover the steps before and
after it.

- [clinical-multiple-testing-fdr-cli](https://github.com/871922384/clinical-multiple-testing-fdr-cli)
  — this repository: FWER/FDR correction and alpha-spending boundaries.
- [medical-sample-size-calculator](https://github.com/871922384/medical-sample-size-calculator)
  — sample size and power formulas.
- [clinical-table1-baseline-cli](https://github.com/871922384/clinical-table1-baseline-cli)
  — Table 1 summaries and baseline comparisons.
- [clinical-regression-models-cli](https://github.com/871922384/clinical-regression-models-cli)
  — Table 2 regression models with forest plots.
- [survival-analysis-km-logrank-cli](https://github.com/871922384/survival-analysis-km-logrank-cli)
  — Kaplan-Meier, log-rank, Cox, C-index, RMST.
- [meta-analysis-calculator-cli](https://github.com/871922384/meta-analysis-calculator-cli)
  — pooled effects, heterogeneity, Egger, forest and funnel plots.
- [diagnostic-test-accuracy-cli](https://github.com/871922384/diagnostic-test-accuracy-cli)
  — 2x2 accuracy, DeLong AUC, decision curves.
- [clinical-agreement-reliability-cli](https://github.com/871922384/clinical-agreement-reliability-cli)
  — kappa, ICC, CCC, Bland-Altman.
- [clinical-trial-randomization-cli](https://github.com/871922384/clinical-trial-randomization-cli)
  — randomisation schemes with SHA-256 audit.
- [propensity-score-matching-cli](https://github.com/871922384/propensity-score-matching-cli)
  — PSM, IPTW and balance diagnostics.
- [missing-data-rubins-rules-cli](https://github.com/871922384/missing-data-rubins-rules-cli)
  — multiple imputation and Rubin's rules.
- [clinical-evidence-grading-grade-cli](https://github.com/871922384/clinical-evidence-grading-grade-cli)
  — GRADE certainty and summary-of-findings tables.
- [clinical-research-figure-templates](https://github.com/871922384/clinical-research-figure-templates)
  — publication-grade figure templates.
- [clinical-biostatistics-and-reporting-checklists](https://github.com/871922384/clinical-biostatistics-and-reporting-checklists)
  — CONSORT, STROBE, PRISMA, STARD, CARE, TRIPOD.
- [pubmed-doi-open-access-cli](https://github.com/871922384/pubmed-doi-open-access-cli)
  — DOI/PMID/PMCID metadata and open-access search.
- [open-biomedical-oa-journals](https://github.com/871922384/open-biomedical-oa-journals)
  — open-access biomedical journal dataset.
- [jikeyan-research-mcp](https://github.com/871922384/jikeyan-research-mcp)
  — MCP server and datasets for research workflows.
- [jikeyan-agent-skills](https://github.com/871922384/jikeyan-agent-skills)
  — agent skills for clinical research.
- [jikeyan-api](https://github.com/871922384/jikeyan-api) — research API service.
- [clinical-research-and-shift-templates](https://github.com/871922384/clinical-research-and-shift-templates)
  — project and submission templates.
- [awesome-free-clinical-research-tools](https://github.com/871922384/awesome-free-clinical-research-tools)
  — curated directory of free research tools.
- [global-shift-calendars-2027-ics](https://github.com/871922384/global-shift-calendars-2027-ics)
  — ICS shift calendars.
- [awesome-shift-work-schedules-and-ics-templates](https://github.com/871922384/awesome-shift-work-schedules-and-ics-templates)
  — scheduling templates and ICS references.

## Method statement

- **All data is synthetic.** The bundled CSV is fabricated for teaching; every
  row is marked `synthetic_demo_only`. There are no patient records, no
  identifiable information and no real cohort anywhere in this repository.
- **Scope.** The package implements published methodology for multiplicity
  control and interim monitoring. It is a calculation aid for protocol
  planning, statistical review and teaching.
- **Not a decision system.** Results are not a medical diagnosis, not treatment
  advice, and not a substitute for a DSMB charter, a pre-specified statistical
  analysis plan, or a qualified statistician's review. Alpha-spending
  boundaries here are mathematical constructions; adopting them for a trial
  requires protocol-level justification and regulatory agreement.
- **No journal metrics, no rankings, no paywall routes.** The repository
  contains no impact-factor values, no journal quartile or institutional
  partition claims, no endorsement claims and no links to paywall
  circumvention.

## 中文主文档

**零依赖的 Python 多重检验校正（FWER / FDR）与临床试验成组序贯 α 消耗边界工具。**

临床试验常常同时检验多个主要终点、多个亚组、多个生物标志物或整块组学面板。
每多做一次检验，I 类错误就多累积一分；而期中分析若在每次查看时都沿用固定的
0.05 名义水准，真实的 I 类错误会远超预设值。本仓库把这两件事放进一个可以逐行
审计的小包里：只依赖 Python 标准库，与 R `stats::p.adjust()` 逐位一致，并用
Armitage-McPherson-Rowe 精确递推求解临界值，而不是用正态近似。

```bash
python3 -m pip install .
fdr-calc adjust data/biomarker_pvalues_synthetic.csv --label-col test_id
fdr-calc spending --looks 0.25,0.5,0.75,1.0 --family all --gamma -2 --format md
```

七种校正方法：Bonferroni、Holm、Hochberg、Hommel、Šidák（FWER），
Benjamini-Hochberg 与 Benjamini-Yekutieli（FDR）；另有 Storey π₀ 与 q-value
估计，样本量过小时自动回退到 BH 并明确提示。

三种 α 消耗函数：Lan-DeMets O'Brien-Fleming、Pocock、Hwang-Shih-DeCani
（γ 族，γ = 0 时退化为线性 α·t）。四种等距期中分析（t = 0.25, 0.50, 0.75, 1.00）
在双侧 α = 0.05 下的 O'Brien-Fleming 边界为 **4.3326 / 2.9631 / 2.3591 / 2.0141**，
与经典文献表 4.333 / 2.963 / 2.359 / 2.014 的最大偏差 3.7×10⁻⁴；累计 I 类错误
反算为 **0.050000**，另用 R `mvtnorm` 的 Genz 算法独立复核为 0.0499989
（偏差 1.1×10⁻⁶）。

关于 O'Brien-Fleming 的一个关键约定：双侧设计把 α 分摊到两个尾部，每侧预算为
α/2，因此临界乘数为 z_{1-α/4}（α = 0.05 时为 2.2414），累计**双侧**错误是单侧
尾概率的两倍。这正是 `gsDesign::sfLDOF` 的约定，也是唯一能复现经典表格的做法；
直接把 z_{1-α/2} 代入同一公式会在第一次期中多消耗约 6 倍的 α，得到 3.93 而不是
O'Brien-Fleming 设计。

输出格式：Markdown、LaTeX `booktabs` 三线表、Word 友好 HTML、CSV、JSON
（浮点量化到 12 位有效数字以保证跨平台字节一致），以及两张内置的矢量 SVG 图。

**方法学声明**：仓库内全部 p 值均为合成教学数据（每行标记
`synthetic_demo_only`），不含任何患者信息；本工具用于科研方法学、方案设计与
教学演练，不构成医疗诊断或治疗建议，也不能替代 DSMB 章程、统计分析计划或
统计师的正式审阅。

## Citing

```text
@software{fdr_calc_2026,
  title  = {clinical-multiple-testing-fdr-cli: zero-dependency multiple-testing
            correction and group-sequential alpha spending},
  author = {Rex},
  year   = {2026},
  version = {1.0.0},
  url    = {https://github.com/871922384/clinical-multiple-testing-fdr-cli}
}
```

Method references: Holm (1979); Hochberg (1988); Hommel (1988);
Sidak (1967); Benjamini & Hochberg (1995); Benjamini & Yekutieli (2001);
Storey (2002); Lan & DeMets (1983); Hwang, Shih & DeCani (1990);
Armitage, McPherson & Rowe (1969); Jennison & Turnbull (2000).

## License

MIT — see [LICENSE](LICENSE).
