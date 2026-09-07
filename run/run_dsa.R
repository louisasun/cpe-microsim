# =============================================================================
# One-way deterministic sensitivity analysis
# =============================================================================
#
# Moves each parameter on its own to a low and a high value, with everything else
# at its base case, and records how far the result moves. Ranking parameters by
# that movement is the tornado.
#
# Low and high are the 2.5th and 97.5th percentiles of the distribution the
# probabilistic analysis samples from, so both analyses rest on one statement of
# uncertainty rather than two.
#
# Two arms, at very different cost:
#
#   cost             re-costs the fixed-parameter output already on disk. Runs no
#                    simulations and takes seconds.
#   epidemiological  re-simulates at each parameter value. Minutes per
#                    configuration.
#
# From the cpe-microsim folder, after run_deterministic.R:
#
#   Rscript run/run_dsa.R --tornado-tat 4
#   Rscript run/run_dsa.R --tornado-tat 4 --arms cost
#   Rscript run/run_dsa.R --tornado-tat 7 --configs C1300_HO8 --iterations 500
#   Rscript run/run_dsa.R --tornado-tat 4 --recalibrate
#
# Options
#   --in DIR         fixed-parameter output. Default outputs/deterministic.
#   --out DIR        where to write. Default outputs/dsa.
#   --configs A,B,C  configurations to analyse. Default: whatever is present.
#   --arms WHICH     cost, epi, or both. Default cost.
#
#                    Cost is the default. Cost parameters never touch the
#                    simulation, so moving one changes nothing about the
#                    epidemiology and the swing is attributable to it alone.
#
#                    Nine of the twelve epidemiological parameters move realised
#                    incidence away from the configuration's target when varied
#                    on their own, so part of their apparent swing is the
#                    incidence moving rather than the parameter acting. The
#                    remaining three (the two clonal proportions and the species
#                    jump) change which strain is passed on rather than how many
#                    acquisitions occur, and are unaffected.
#
#                    --recalibrate holds incidence at target and removes the
#                    confounding, at the cost of departing from the conventional
#                    form of the analysis. run_parameter_importance.R answers the
#                    same question from the probabilistic draws instead, where
#                    the problem does not arise.
#   --iterations N   simulations per parameter value, epidemiological arm only.
#                    Default 200. The same seeds are used at every value, so the
#                    stochastic error is shared and mostly cancels between them.
#   --tats A,B,C     turnaround times. Default: those in the input.
#   --tornado-tat T  turnaround time the tornado is ranked at. Required. The
#                    ranking depends on it, so no default is supplied; the
#                    turnaround times available in the input are listed if it
#                    is omitted.
#   --comparator NM  strategy1 or strategy2. Default strategy1.
#   --recalibrate    recalibrate beta at each parameter value, holding realised
#                    incidence at the configuration's target. Off by default,
#                    which is the conventional form.
#
# Outputs, per configuration:
#   dsa_results_*    every parameter, level and turnaround time
#   dsa_tornado_*    parameters ranked by swing, at the chosen turnaround time
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

get_opt <- function(name, default = NULL) {
  i <- match(name, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop(name, " needs a value.", call. = FALSE)
  args[i + 1L]
}
has_flag <- function(name) name %in% args

if (!file.exists(file.path("R", "00_load.R"))) {
  stop("Run this from the cpe-microsim folder. Current working directory: ", getwd(),
       call. = FALSE)
}
source(file.path("R", "00_load.R"))

in_dir  <- get_opt("--in", file.path("outputs", "deterministic"))
out_dir <- get_opt("--out", file.path("outputs", "dsa"))
arms    <- get_opt("--arms", "cost")
n_iterations <- as.integer(get_opt("--iterations", "200"))
comparator   <- get_opt("--comparator", "strategy1")
recalibrate  <- has_flag("--recalibrate")

if (!arms %in% c("cost", "epi", "both")) {
  stop("--arms must be cost, epi or both.", call. = FALSE)
}
if (is.null(get_opt("--tornado-tat"))) {
  stop("--tornado-tat is required: give the turnaround time the tornado is ",
       "ranked at, in days. The ranking depends on it, so no default is ",
       "supplied.", call. = FALSE)
}
if (!dir.exists(in_dir)) {
  stop("Input directory not found: ", in_dir,
       "\nRun run_deterministic.R first.", call. = FALSE)
}

det_files <- list.files(in_dir, pattern = "^psa_iteration_detection_.*\\.csv$",
                        full.names = TRUE)
if (length(det_files) == 0L) {
  stop("No fixed-parameter output in ", normalizePath(in_dir),
       "\nRun run_deterministic.R first.", call. = FALSE)
}

config_of <- function(path) {
  b <- sub("^psa_iteration_detection_", "", basename(path))
  sub("\\.csv$", "", b)
}
available <- unique(vapply(det_files, config_of, character(1)))
wanted <- get_opt("--configs")
configs <- if (is.null(wanted)) available else trimws(strsplit(wanted, ",")[[1]])
missing <- setdiff(configs, available)
if (length(missing) > 0L) {
  stop("No fixed-parameter output for: ", paste(missing, collapse = ", "),
       "\nPresent: ", paste(available, collapse = ", "), call. = FALSE)
}

ranges <- dsa_ranges()

cat(strrep("=", 72), "\n")
cat("  One-way deterministic sensitivity analysis\n")
cat("  Comparator:     ", comparator, "\n", sep = "")
cat("  Arms:           ", arms, "\n", sep = "")
if (arms != "cost") {
  cat("  Iterations:     ", n_iterations, " per parameter value\n", sep = "")
  cat("  Beta:           ",
      if (recalibrate) "recalibrated at each value, incidence held at target"
      else "held at the configuration's calibrated value", "\n", sep = "")
}
cat("  Configurations: ", paste(configs, collapse = ", "), "\n", sep = "")
cat(strrep("=", 72), "\n")

cat("\nParameter ranges, from the distributions the probabilistic analysis samples\n\n")
print(ranges, row.names = FALSE, digits = 4)

t_start <- Sys.time()
all_results <- list()
all_tornado <- list()

for (cfg in configs) {
  cat("\n", strrep("-", 72), "\n", cfg, "\n", sep = "")
  flush.console()

  det <- utils::read.csv(file.path(in_dir, paste0("psa_iteration_detection_", cfg, ".csv")),
                         stringsAsFactors = FALSE)
  cc <- utils::read.csv(file.path(in_dir, paste0("psa_iteration_case_counts_", cfg, ".csv")),
                        stringsAsFactors = FALSE)

  tats <- { v <- get_opt("--tats")
            if (is.null(v)) sort(unique(det$wgs_tat)) else as.numeric(strsplit(v, ",")[[1]]) }

  parts <- list()

  if (arms %in% c("cost", "both")) {
    cat("  cost parameters, re-costing the output on disk\n")
    d <- dsa_cost_arm(det[det$wgs_tat %in% tats, ], cc, cfg, ranges, comparator)
    d$realised_incidence <- NA_real_; d$beta <- NA_real_; d$recalibrated <- NA
    parts[[length(parts) + 1L]] <- d
  }

  if (arms %in% c("epi", "both")) {
    cat("  epidemiological parameters, re-simulating\n")
    d <- dsa_epi_arm(cfg, ranges, n_iterations = n_iterations, tats = tats,
                     comparator = comparator, recalibrate = recalibrate)
    parts[[length(parts) + 1L]] <- d
  }

  res <- do.call(rbind, parts)

  tt <- get_opt("--tornado-tat")
  tornado_tat <- as.numeric(tt)
  if (is.na(tornado_tat) || !(tornado_tat %in% res$wgs_tat)) {
    stop("--tornado-tat ", tt, " is not present in this input. Available: ",
         paste(sort(unique(res$wgs_tat)), collapse = ", "), " days.")
  }

  tor <- dsa_tornado(res, tornado_tat)
  write_dsa(res, tor, out_dir, cfg)

  cat(sprintf("\n  Ranked by effect on cost per life year gained at %g days\n\n",
              tornado_tat))
  print(head(tor[, c("parameter", "group", "at_low", "at_high", "swing",
                     "swing_pct_of_base")], 10),
        row.names = FALSE, digits = 5)

  all_results[[cfg]] <- res
  all_tornado[[cfg]] <- tor
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(do.call(rbind, all_results),
                 file.path(out_dir, "dsa_results_all.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, all_tornado),
                 file.path(out_dir, "dsa_tornado_all.csv"), row.names = FALSE)

cat("\n", strrep("=", 72), "\n", sep = "")
cat(sprintf("  Complete in %.1f minutes. Written to %s\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins")),
            normalizePath(out_dir, mustWork = FALSE)))
cat(strrep("=", 72), "\n")
