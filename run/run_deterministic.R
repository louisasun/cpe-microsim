# =============================================================================
# Fixed-parameter runs across the configuration grid
# =============================================================================
#
# Every iteration uses the base-case parameter values and the configuration's
# calibrated beta, differing only in its random seed. The spread across
# iterations is the model's own stochastic variation, not parameter uncertainty.
#
# This is the run the main results tables come from. It sweeps the whole grid in
# one invocation, because each configuration takes minutes rather than hours.
#
# The output carries the same columns as a probabilistic run, so the same
# analysis script reads it. The twelve parameter columns are constant down the
# file, which is what records the values the run used.
#
# From the cpe-microsim folder:
#
#   Rscript run/run_deterministic.R
#   Rscript run/run_deterministic.R --census 300,700,1300,1700
#   Rscript run/run_deterministic.R --configs C1300_HO8,C1700_HO15
#   Rscript run/run_deterministic.R --iterations 500 --out outputs/deterministic
#
# Options
#   --iterations N    iterations per configuration. Default 500.
#   --configs A,B,C   configurations to run. Default: every one defined.
#   --census A,B,C    restrict to these hospital sizes.
#   --tats A,B,C      WGS turnaround times in days. Default 3,4,5,6,7,10,14,21.
#   --out DIR         output directory. Default outputs/deterministic.
#   --cores N         parallel workers. Default: all cores but one.
#
# A configuration that fails stops that configuration and not the sweep. Every
# failure is listed at the end, so a long sweep does not have to be watched.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

get_opt <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop(name, " needs a value.", call. = FALSE)
  args[i + 1L]
}

if (!file.exists(file.path("R", "00_load.R"))) {
  stop("Run this from the cpe-microsim folder. Current working directory: ", getwd(),
       call. = FALSE)
}
source(file.path("R", "00_load.R"))

n_iterations <- as.integer(get_opt("--iterations", "500"))
out_dir <- get_opt("--out", file.path("outputs", "deterministic"))
n_cores <- { v <- get_opt("--cores"); if (is.null(v)) NULL else as.integer(v) }
tats <- { v <- get_opt("--tats")
          if (is.null(v)) PSA_TATS_DEFAULT else as.numeric(strsplit(v, ",")[[1]]) }

configs <- list_configs()

v <- get_opt("--configs")
if (!is.null(v)) {
  want <- trimws(strsplit(v, ",")[[1]])
  unknown <- setdiff(want, configs)
  if (length(unknown) > 0L) {
    stop("Unknown configuration(s): ", paste(unknown, collapse = ", "),
         "\nAvailable: ", paste(configs, collapse = ", "), call. = FALSE)
  }
  configs <- want
}

v <- get_opt("--census")
if (!is.null(v)) {
  keep <- as.numeric(strsplit(v, ",")[[1]])
  unknown <- setdiff(keep, unique(CONFIG_LOOKUP$census))
  if (length(unknown) > 0L) {
    stop("No configurations at census ", paste(unknown, collapse = ", "),
         "\nAvailable: ", paste(sort(unique(CONFIG_LOOKUP$census)), collapse = ", "),
         call. = FALSE)
  }
  configs <- intersect(configs, CONFIG_LOOKUP$label[CONFIG_LOOKUP$census %in% keep])
}

if (length(configs) == 0L) stop("No configurations selected.", call. = FALSE)

cat(strrep("=", 72), "\n")
cat("  Fixed-parameter sweep\n")
cat(sprintf("  %d configurations x %d iterations x %d turnaround times\n",
            length(configs), n_iterations, length(tats)))
cat(sprintf("  %s\n", paste(configs, collapse = ", ")))
cat(strrep("=", 72), "\n")

t_start <- Sys.time()
done <- character(0)
failed <- list()
summaries <- list()

for (k in seq_along(configs)) {
  label <- configs[k]
  cat(sprintf("\n[%d/%d] %s\n", k, length(configs), label))
  flush.console()

  res <- tryCatch({
    psa <- run_deterministic(label, n_iterations = n_iterations, tats = tats,
                             n_cores = n_cores, verbose = FALSE)
    write_psa(psa, out_dir, label)
    psa
  }, error = function(e) {
    cat("  FAILED: ", conditionMessage(e), "\n", sep = "")
    failed[[label]] <<- conditionMessage(e)
    NULL
  })

  if (is.null(res)) next

  hr <- res$case_counts$ho_rate
  target <- res$config$ho_target
  off <- (mean(hr) - target) / target * 100
  cat(sprintf("  incidence %.2f against a target of %g (%+.1f%%), %.1f minutes\n",
              mean(hr), target, off, res$elapsed_mins))
  if (abs(off) > 15) {
    cat("  NOTE: more than 15% from target. Check the calibrated beta for this\n")
    cat("  configuration before using it.\n")
  }

  done <- c(done, label)
  summaries[[label]] <- data.frame(
    config = label, census = res$config$census, ho_target = target,
    n_iterations = n_iterations,
    ho_rate_mean = mean(hr), ho_rate_sd = stats::sd(hr),
    ho_rate_q025 = unname(stats::quantile(hr, 0.025)),
    ho_rate_q975 = unname(stats::quantile(hr, 0.975)),
    pct_off_target = off,
    n_co_mean = mean(res$case_counts$n_co),
    n_ho_mean = mean(res$case_counts$n_ho),
    elapsed_mins = res$elapsed_mins,
    stringsAsFactors = FALSE
  )
}

elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))

if (length(summaries) > 0L) {
  s <- do.call(rbind, summaries)
  s <- s[order(s$census, s$ho_target), ]
  utils::write.csv(s, file.path(out_dir, "deterministic_grid_summary.csv"),
                   row.names = FALSE)

  cat("\n", strrep("=", 72), "\n", sep = "")
  cat("  Calibration across the grid\n")
  cat(strrep("=", 72), "\n\n")
  print(s[, c("config", "ho_target", "ho_rate_mean", "pct_off_target",
              "n_ho_mean", "elapsed_mins")],
        row.names = FALSE, digits = 4)
}

cat("\n", strrep("=", 72), "\n", sep = "")
cat(sprintf("  %d of %d configurations completed in %.1f minutes.\n",
            length(done), length(configs), elapsed))
if (length(failed) > 0L) {
  cat("\n  FAILED:\n")
  for (nm in names(failed)) cat("    ", nm, ": ", failed[[nm]], "\n", sep = "")
  cat("\n  Rerun those alone with --configs once the cause is fixed.\n")
}
cat(sprintf("\n  Written to %s\n", normalizePath(out_dir, mustWork = FALSE)))
cat(strrep("=", 72), "\n")

if (length(failed) > 0L) quit(status = 1L)
