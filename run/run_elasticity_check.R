# =============================================================================
# Measure how incidence responds to beta, inside a probabilistic draw
# =============================================================================
#
# The calibration search steps by (target / observed) to the power of one over
# the elasticity of incidence with respect to beta. That elasticity comes from
# the calibrated configuration grid, where it is measured ACROSS configurations
# with every other parameter at its base value.
#
# Inside a draw the other parameters have moved, and the local response can be
# quite different. If the assumed value is steeper than the truth, every step
# moves beta less far than it should: the search under-corrects, approaches the
# target from one side, and can run out of evaluations before arriving. That is
# visible afterwards as calibration failures clustered below target.
#
# This measures the local elasticity directly. For each of a small number of
# draws it evaluates incidence at the configuration's calibrated beta and again
# at a slightly higher beta, using the same simulation seeds at both, and takes
# the slope on the log scale. Common seeds matter here: without them the slope is
# one noisy difference divided by another.
#
# It takes a few minutes, and it measures a value that would otherwise be assumed.
#
# From the cpe-microsim folder:
#
#   Rscript run/run_elasticity_check.R C1700_HO15
#   Rscript run/run_elasticity_check.R C1300_HO8 --draws 30 --replicates 30
#
# Options
#   --draws N        parameter draws to test. Default 20.
#   --replicates N   simulations per beta per draw. Default 30, matching the run.
#   --step F         beta multiplier for the second evaluation. Default 1.20.
#                    Large enough that the response clears the noise, small
#                    enough to stay local.
#   --cores N        parallel workers. Default: all cores but one.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0L || args[1] %in% c("-h", "--help")) {
  cat("Usage: Rscript run/run_elasticity_check.R <CONFIG> [options]\n")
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

n_draws <- as.integer(get_opt("--draws", "20"))
n_reps  <- as.integer(get_opt("--replicates", "30"))
step    <- as.numeric(get_opt("--step", "1.20"))
n_cores <- { v <- get_opt("--cores"); if (is.null(v)) NULL else as.integer(v) }
if (is.null(n_cores)) n_cores <- max(1L, parallel::detectCores() - 1L)

cfg <- get_config(label)
base_params <- build_params(census = cfg$census, n_wards = cfg$n_wards,
                            beta_direct = cfg$beta)

cat(strrep("=", 72), "\n")
cat("  Local elasticity of incidence with respect to beta\n")
cat(sprintf("  %s: %d beds, %d wards, incidence target %g\n",
            label, as.integer(cfg$census), as.integer(cfg$n_wards), cfg$ho_target))
cat(sprintf("  %d draws, %d replicates per beta, beta stepped by %.2f\n",
            n_draws, n_reps, step))
cat(sprintf("  Grid value currently assumed: %.2f\n", cfg$elasticity))
cat(sprintf("  %d simulations in total\n", n_draws * n_reps * 2L))
cat(strrep("=", 72), "\n\n")

use_fork <- .Platform$OS.type != "windows" && n_cores > 1L
t0 <- Sys.time()

one_draw <- function(i) {
  p <- sample_psa_params(base_params, seed = PSA_SEED_PARAMS + i)
  seeds <- PSA_SEED_CALIBRATION + (i - 1L) * 1000L + seq_len(n_reps)
  lo <- evaluate_beta(p, cfg$beta, seeds)
  hi <- evaluate_beta(p, cfg$beta * step, seeds)
  slope <- if (lo$mean_rate > 0 && hi$mean_rate > 0) {
    log(hi$mean_rate / lo$mean_rate) / log(step)
  } else NA_real_
  data.frame(draw = i, rate_at_base = lo$mean_rate, rate_at_step = hi$mean_rate,
             elasticity = slope, stringsAsFactors = FALSE)
}

res <- if (use_fork) {
  parallel::mclapply(seq_len(n_draws), one_draw, mc.cores = n_cores, mc.set.seed = TRUE)
} else {
  lapply(seq_len(n_draws), one_draw)
}
if (any(vapply(res, function(r) is.null(r) || !is.data.frame(r), logical(1)))) {
  stop("A draw failed. Rerun with fewer cores if this is a memory problem.",
       call. = FALSE)
}
d <- do.call(rbind, res)

e <- d$elasticity[is.finite(d$elasticity)]
if (length(e) < 5L) {
  stop("Only ", length(e), " draws produced a usable slope. Incidence may be ",
       "reaching zero at the lower beta; try a larger --step.", call. = FALSE)
}

cat(sprintf("Completed in %.1f minutes.\n\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(d, row.names = FALSE, digits = 4)

med <- stats::median(e)
cat("\n", strrep("-", 72), "\n", sep = "")
cat(sprintf("Assumed (from the configuration grid) : %.2f\n", cfg$elasticity))
cat(sprintf("Observed within draws, median         : %.2f\n", med))
cat(sprintf("                       quartiles      : %.2f to %.2f\n",
            stats::quantile(e, 0.25), stats::quantile(e, 0.75)))
cat(sprintf("                       range          : %.2f to %.2f\n",
            min(e), max(e)))
cat(sprintf("  usable slopes: %d of %d draws\n", length(e), n_draws))
cat(strrep("-", 72), "\n\n")

ratio <- med / cfg$elasticity
if (ratio < 0.8) {
  cat(sprintf("The grid value is %.0f%% steeper than the draws exhibit.\n",
              100 * (1 / ratio - 1)))
  cat("Every step therefore moves beta less far than it should, which is why the\n")
  cat("failures sit below target rather than scattered either side.\n\n")
  cat(sprintf("Pass  --elasticity %.1f  to the run.\n", med))
  cat("A value at or slightly above the observed median is the safe choice: too\n")
  cat("steep under-corrects and converges slowly, too shallow overshoots.\n")
} else if (ratio > 1.25) {
  cat("The grid value is shallower than the draws exhibit, so steps overshoot\n")
  cat("and the search oscillates. Failures should be scattered either side of\n")
  cat(sprintf("target rather than below it. Pass  --elasticity %.1f\n", med))
} else {
  cat("The grid value matches what the draws exhibit, so convergence is limited\n")
  cat("by the number of evaluations allowed rather than by the assumed elasticity.\n")
}
