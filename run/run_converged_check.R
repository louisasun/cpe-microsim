# =============================================================================
# Effect of dropping the draws that missed the calibration tolerance
# =============================================================================
#
# Some draws finish their evaluation budget without bringing realised incidence
# inside the tolerance. This recomputes the analysis twice, on all draws and on
# the converged ones alone, and reports the difference.
#
# The draws that missed are kept in the reported analysis. This check establishes
# whether they matter. Showing that a result is unchanged by their removal is a
# stronger statement than having had no failures, because it is checked rather
# than assumed.
#
# Each draw keeps its own cost draw when the set is subsetted, so the two runs
# differ only in which draws are present.
#
# It runs no simulations.
#
# From the cpe-microsim folder:
#
#   Rscript run/run_converged_check.R C1300_HO8
#   Rscript run/run_converged_check.R C1300_HO8 --in outputs/rep50
#
# Options
#   --in DIR          where the probabilistic output is. Default outputs.
#   --le N            remaining life expectancy. Default 8.
#   --rate R          discount rate. Default 0.03.
#   --threshold T     reference value used by the proportion rule, in SGD per
#                     life year gained. Default 75000.
#   --comparator NM   strategy1 or strategy2. Default strategy1.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0L || args[1] %in% c("-h", "--help")) {
  cat("Usage: Rscript run/run_converged_check.R <CONFIG> [options]\n")
  quit(status = if (length(args) == 0L) 1L else 0L)
}

label <- args[1]
opts <- args[-1]
get_opt <- function(name, default = NULL) {
  i <- match(name, opts)
  if (is.na(i)) return(default)
  if (i == length(opts)) stop(name, " needs a value.", call. = FALSE)
  opts[i + 1L]
}

if (!file.exists(file.path("R", "00_load.R"))) {
  stop("Run this from the cpe-microsim folder. Current working directory: ", getwd(),
       call. = FALSE)
}
source(file.path("R", "00_load.R"))

in_dir     <- get_opt("--in", "outputs")
le         <- as.numeric(get_opt("--le", "8"))
rate       <- as.numeric(get_opt("--rate", "0.03"))
threshold  <- as.numeric(get_opt("--threshold", "75000"))
comparator <- get_opt("--comparator", "strategy1")

grab <- function(prefix) {
  fs <- list.files(in_dir, pattern = sprintf("^%s_%s(_.*)?\\.csv$", prefix, label),
                   full.names = TRUE)
  if (length(fs) == 0L) {
    stop("No ", prefix, " file for ", label, " in ", normalizePath(in_dir),
         call. = FALSE)
  }
  do.call(rbind, lapply(fs, utils::read.csv, stringsAsFactors = FALSE))
}

det <- grab("psa_iteration_detection")
cc  <- grab("psa_iteration_case_counts")
cal <- grab("psa_iteration_calibration")

if (all(is.na(cal$converged))) {
  stop("This run was not recalibrated, so there is nothing to check.",
       call. = FALSE)
}

keep <- cal$iteration[!is.na(cal$converged) & cal$converged]
n_all <- length(unique(det$iteration))
n_keep <- length(keep)

cat(strrep("=", 72), "\n")
cat("  Effect of the draws that missed the calibration tolerance\n")
cat("  ", label, ", comparator ", comparator, "\n", sep = "")
cat(sprintf("  %d draws, %d converged, %d dropped (%.1f%%)\n",
            n_all, n_keep, n_all - n_keep, 100 * (n_all - n_keep) / n_all))
cat(strrep("=", 72), "\n")

if (n_keep == n_all) {
  cat("\nEvery draw converged. Nothing to compare.\n")
  quit(status = 0L)
}
if (n_keep < 50L) {
  stop("Only ", n_keep, " draws converged. Too few to compare against.",
       call. = FALSE)
}

miss <- cal[!cal$converged, ]
cat(sprintf("\nAmong the dropped draws: %d below target, %d above, median error %+.1f%%\n",
            sum(miss$error < 0), sum(miss$error > 0), 100 * stats::median(miss$error)))

settings <- CEA_SETTINGS
settings$remaining_le <- le
settings$base_le <- le
settings$discount_rate <- rate
settings$discount_rate_sensitivity <- rate
settings$thresholds <- sort(unique(c(CEA_SETTINGS$thresholds, threshold)))

a <- run_cea(det, cc, config = label, comparator = comparator, settings = settings)
b <- run_cea(det[det$iteration %in% keep, ], cc[cc$iteration %in% keep, ],
             config = label, comparator = comparator, settings = settings)

pick <- function(x) {
  r <- x$ratios[x$ratios$remaining_le == le & x$ratios$discount_rate == rate, ]
  r[, c("wgs_tat", "delta_cost_mean", "delta_acquisitions_mean", "cost_per_lyg")]
}
m <- merge(pick(a), pick(b), by = "wgs_tat", suffixes = c("_all", "_conv"))
m$cost_per_lyg_diff_pct <- 100 * (m$cost_per_lyg_all / m$cost_per_lyg_conv - 1)
m$acquisitions_diff_pct <- 100 * (m$delta_acquisitions_mean_all /
                                  m$delta_acquisitions_mean_conv - 1)

cat("\n\nCost per life year gained, and acquisitions averted\n\n")
print(m[, c("wgs_tat", "cost_per_lyg_all", "cost_per_lyg_conv",
            "cost_per_lyg_diff_pct", "acquisitions_diff_pct")],
      row.names = FALSE, digits = 5)

pickn <- function(x) {
  n <- x$nmb[x$nmb$remaining_le == le & x$nmb$discount_rate == rate &
             x$nmb$threshold == threshold, ]
  n[, c("wgs_tat", "pct_positive")]
}
p <- merge(pickn(a), pickn(b), by = "wgs_tat", suffixes = c("_all", "_conv"))
p$diff <- p$pct_positive_all - p$pct_positive_conv

cat(sprintf("\n\nProportion of draws with positive net monetary benefit at SGD %s\n\n",
            formatC(threshold, format = "d", big.mark = ",")))
print(p, row.names = FALSE, digits = 4)

worst_ratio <- max(abs(m$cost_per_lyg_diff_pct), na.rm = TRUE)
worst_prop  <- max(abs(p$diff), na.rm = TRUE)

cat("\n", strrep("-", 72), "\n", sep = "")
cat(sprintf("Largest movement in cost per life year gained: %.1f%%\n", worst_ratio))
cat(sprintf("Largest movement in the proportion rule: %.1f percentage points\n",
            worst_prop))
cat("\n")
if (worst_ratio < 2 && worst_prop < 2) {
  cat("The draws that missed the tolerance do not change the result. That can be\n")
  cat("stated as a checked fact rather than an assumption.\n")
} else {
  cat("The draws that missed the tolerance do move the result. Report the\n")
  cat("movement, or rerun with a larger evaluation budget so that fewer miss.\n")
}
cat(strrep("-", 72), "\n")
