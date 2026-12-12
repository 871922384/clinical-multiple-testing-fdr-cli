#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# R 4.6.1 cross-check for clinical-multiple-testing-fdr-cli
#
# Runs with base R only.  With mvtnorm installed it additionally recomputes the
# type I error of the Python boundaries with an independent multivariate normal
# algorithm (Genz), which is the strongest check that the
# Armitage-McPherson-Rowe recursion in group_sequential.py is correct.
#
# Usage:
#   Rscript examples/r_fdr_cross_check.R [--csv=FILE] [--out=FILE] [--bounds=FILE]
#
#   --csv     p-value CSV (default: data/biomarker_pvalues_synthetic.csv)
#   --out     write results as JSON
#   --bounds  CSV with columns t,z produced by the Python side; triggers the
#             mvtnorm verification of the cumulative type I error
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^--", name, "="), "", hit[[1]])
}

csv_path <- opt("csv", "data/biomarker_pvalues_synthetic.csv")
out_path <- opt("out", NULL)
bounds_path <- opt("bounds", NULL)

cat(sprintf("R %s.%s\n", R.version$major, R.version$minor))

# --- Part 1: p.adjust for every built-in method ----------------------------
df <- read.csv(csv_path, stringsAsFactors = FALSE)
p <- df$p_value
methods <- c("bonferroni", "holm", "hochberg", "hommel", "BH", "BY")
adjusted <- lapply(methods, function(m) p.adjust(p, method = m))
names(adjusted) <- methods

cat(sprintf("\np.adjust on %d synthetic p-values (n = %d)\n", length(p), length(p)))
cat(sprintf("%-12s %10s %10s %10s\n", "method", "min", "median", "max"))
for (m in methods) {
  v <- adjusted[[m]]
  cat(sprintf("%-12s %10.4g %10.4g %10.4g\n", m, min(v), median(v), max(v)))
}
if (!"sidak" %in% p.adjust.methods) {
  cat("\nnote: R 4.6.1 no longer ships method = \"sidak\"; ",
      "the Sidak column is verified against 1 - (1 - p)^n in the Python tests.\n",
      sep = "")
}

# A stress vector with ties, exact zeros and ones.
p_stress <- c(0, 0.0001, 0.0001, 0.02, 0.02, 0.02, 0.5, 1)
stress <- lapply(methods, function(m) p.adjust(p_stress, method = m))
names(stress) <- methods

# --- Part 2: Lan-DeMets spending functions ---------------------------------
looks <- c(0.25, 0.5, 0.75, 1)
alpha <- 0.05

# Two-sided O'Brien-Fleming.  The per-side budget is alpha/2, so the critical
# multiplier is qnorm(1 - alpha/4) and the cumulative two-sided error is
# twice the per-side tail.
z_of <- qnorm(1 - alpha / 4)
spend_of <- 2 * (2 * pnorm(-z_of / sqrt(looks)))
spend_pocock <- alpha * log(1 + (exp(1) - 1) * looks)
gamma <- -2
spend_hsd <- alpha * (1 - exp(-gamma * looks)) / (1 - exp(-gamma))

cat("\nLan-DeMets cumulative spending (two-sided alpha = 0.05)\n")
cat(sprintf("%6s %14s %14s %14s\n", "t", "O'Brien-Fleming", "Pocock", "HSD(-2)"))
for (i in seq_along(looks)) {
  cat(sprintf("%6.2f %14.8g %14.8g %14.8g\n",
              looks[i], spend_of[i], spend_pocock[i], spend_hsd[i]))
}

# --- Part 3: independent mvtnorm check of the Python boundaries ------------
mv <- list(available = FALSE, cumulative = NA_real_, pass = NA)
if (!is.null(bounds_path) && file.exists(bounds_path)) {
  if (requireNamespace("mvtnorm", quietly = TRUE)) {
    b <- read.csv(bounds_path, stringsAsFactors = FALSE)
    tk <- b$t
    zk <- b$z
    rho <- outer(tk, tk, function(a, c) sqrt(pmin(a, c) / pmax(a, c)))
    diag(rho) <- 1
    if (length(tk) == 1L) {
      cum <- 2 * pnorm(-zk[1])
    } else {
      cum <- 1 - as.numeric(mvtnorm::pmvnorm(
        lower = -zk, upper = zk, sigma = rho,
        abseps = 1e-12, maxpts = 1e7, algorithm = mvtnorm::Miwa()
      ))
    }
    mv$available <- TRUE
    mv$cumulative <- cum
    mv$pass <- abs(cum - alpha) < 5e-6
    cat(sprintf("\nmvtnorm check: P(cross | boundaries) = %.10f, |diff| = %.2e -> %s\n",
                cum, abs(cum - alpha), if (mv$pass) "PASS" else "FAIL"))
  } else {
    cat("\nmvtnorm not installed: skipping the independent boundary check.\n")
  }
}

# --- JSON output ------------------------------------------------------------
jnum <- function(x) {
  out <- formatC(x, digits = 17, format = "g")
  out[!is.finite(x)] <- "null"
  out
}
jarr <- function(v) paste0("[", paste(jnum(v), collapse = ","), "]")
jobj <- function(xs) {
  paste0("{", paste(sprintf('"%s":%s', names(xs), vapply(xs, identity, "")),
                    collapse = ","), "}")
}

if (!is.null(out_path)) {
  payload <- paste0(
    "{",
    '"r_version":"', R.version$major, ".", R.version$minor, '",',
    '"p_values":', jarr(p), ",",
    '"methods":["', paste(methods, collapse = '","'), '"],',
    '"adjusted":', jobj(lapply(adjusted, jarr)), ",",
    '"stress_p":', jarr(p_stress), ",",
    '"stress_adjusted":', jobj(lapply(stress, jarr)), ",",
    '"looks":', jarr(looks), ",",
    '"spending":{"of":', jarr(spend_of),
    ',"pocock":', jarr(spend_pocock),
    ',"hsd":', jarr(spend_hsd), "},",
    '"mvtnorm":{"available":', tolower(as.character(mv$available)),
    ',"cumulative":', if (is.na(mv$cumulative)) "null" else jnum(mv$cumulative),
    ',"pass":', if (is.na(mv$pass)) "null" else tolower(as.character(mv$pass)), "}",
    "}"
  )
  writeLines(payload, out_path)
  cat(sprintf("\nwrote %s\n", out_path))
}

if (isTRUE(mv$available) && !isTRUE(mv$pass)) quit(status = 1)
