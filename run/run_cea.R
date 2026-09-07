# =============================================================================
# Run the cost-effectiveness analysis
# =============================================================================
#
# Reads the per-draw detection metrics and case counts written by run_psa.R and
# produces the analysis in four parts:
#
#   acquisitions averted             the effect measure, undiscounted, with no
#                                    monetary value attached
#   cost per life year gained        the ratio test, against the reference values
#   net monetary benefit             expected value at each reference value
#   proportion of draws above zero   the share of draws in which net monetary
#                                    benefit is positive, at each reference value
#
# It runs no simulations. Where a configuration was split into draw ranges across
# machines, the ranges are concatenated first.
#
# From the cpe-microsim folder:
#
#   Rscript run/run_cea.R
#   Rscript run/run_cea.R --in outputs --out outputs/cea
#   Rscript run/run_cea.R --comparator strategy2
#
# Options
#   --in DIR          where the PSA outputs are. Default outputs.
#   --out DIR         where to write. Default outputs/cea.
#   --configs A,B,C   configurations to analyse. Default: whatever is present.
#   --comparator NAME strategy1 or strategy2. Default strategy1.
#   --costs MODE      sampled or mean. Default sampled. Use mean for a
#                     fixed-parameter run, where sampling costs over iterations
#                     that share one parameter set would present stochastic
#                     spread as though it were economic uncertainty.
#
# Strategy 1 is the rule hospitals run and is the primary comparator. Strategy 2
# is a liberal rule nobody operates, and is reported as a sensitivity analysis on
# the choice of comparator.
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

in_dir  <- get_opt("--in", "outputs")
out_dir <- get_opt("--out", file.path("outputs", "cea"))
comparator <- get_opt("--comparator", "strategy1")
cost_mode  <- get_opt("--costs", "sampled")

if (!comparator %in% c("strategy1", "strategy2")) {
  stop("--comparator must be strategy1 or strategy2.", call. = FALSE)
}
if (!cost_mode %in% c("sampled", "mean")) {
  stop("--costs must be sampled or mean.", call. = FALSE)
}
if (!dir.exists(in_dir)) stop("Input directory not found: ", in_dir, call. = FALSE)


# -----------------------------------------------------------------------------
# Gather the PSA outputs, concatenating any split draw ranges
# -----------------------------------------------------------------------------

det_files <- list.files(in_dir, pattern = "^psa_iteration_detection_.*\\.csv$",
                        full.names = TRUE)
if (length(det_files) == 0L) {
  stop("No PSA detection output found in ", normalizePath(in_dir),
       "\nRun run_psa.R first.", call. = FALSE)
}

config_of <- function(path) {
  b <- sub("^psa_iteration_detection_", "", basename(path))
  b <- sub("\\.csv$", "", b)
  # Strip a trailing draw range and any run tag, leaving the configuration label.
  sub("_[0-9]+-[0-9]+(_.*)?$", "", sub("_pilot$", "", b))
}

available <- unique(vapply(det_files, config_of, character(1)))
wanted <- get_opt("--configs")
configs <- if (is.null(wanted)) available else strsplit(wanted, ",")[[1]]
missing <- setdiff(configs, available)
if (length(missing) > 0L) {
  stop("No PSA output for: ", paste(missing, collapse = ", "),
       "\nPresent: ", paste(available, collapse = ", "), call. = FALSE)
}

cat(strrep("=", 72), "\n")
cat("  Cost-effectiveness analysis\n")
cat("  Comparator: ", comparator, "\n", sep = "")
cat("  Costs: ", cost_mode, "\n", sep = "")
cat("  Configurations: ", paste(configs, collapse = ", "), "\n", sep = "")
cat(strrep("=", 72), "\n")

manifest_files <- list.files(in_dir, pattern = "^psa_run_manifest_.*\\.csv$",
                             full.names = TRUE)
if (length(manifest_files) > 0L) {
  mf <- do.call(rbind, lapply(manifest_files, utils::read.csv,
                              stringsAsFactors = FALSE))
  cat("\nSettings the inputs were produced under\n\n")
  print(mf[, c("config", "n_draws", "n_replicates", "tolerance", "max_steps",
               "recalibrated", "pct_converged")], row.names = FALSE)
  varying <- vapply(c("n_replicates", "tolerance", "max_steps", "recalibrated",
                      "sampled_parameters", "turnaround_days"),
                    function(k) k %in% names(mf) && length(unique(mf[[k]])) > 1L,
                    logical(1))
  if (any(varying)) {
    stop("The inputs were produced under different settings (",
         paste(names(varying)[varying], collapse = ", "),
         ").\nAnalysing them together would mix runs that are not comparable. ",
         "Point --in at one run's directory.", call. = FALSE)
  }
}

read_all <- function(prefix, config) {
  fs <- list.files(in_dir, pattern = sprintf("^%s_%s(_.*)?\\.csv$", prefix, config),
                   full.names = TRUE)
  if (length(fs) == 0L) stop("No ", prefix, " file for ", config, call. = FALSE)
  d <- do.call(rbind, lapply(fs, utils::read.csv, stringsAsFactors = FALSE))
  if (anyDuplicated(unique(d[, intersect(names(d), c("iteration", "wgs_tat", "method"))]))) {
    stop("Duplicate draws found for ", config,
         ". Overlapping draw ranges must not be combined.", call. = FALSE)
  }
  d
}

all_acq <- all_ratio <- all_nmb <- all_break <- list()

for (cfg in configs) {
  cat("\n", cfg, "\n", sep = "")
  det <- read_all("psa_iteration_detection", cfg)
  cc  <- read_all("psa_iteration_case_counts", cfg)
  cat(sprintf("  %d draws, turnaround times %s\n",
              length(unique(det$iteration)),
              paste(sort(unique(det$wgs_tat)), collapse = ", ")))

  cea <- run_cea(det, cc, config = cfg, comparator = comparator,
                 cost_mode = cost_mode)
  write_cea(cea, out_dir, cfg)

  base <- cea$ratios[cea$ratios$remaining_le == CEA_SETTINGS$base_le &
                     cea$ratios$discount_rate == CEA_SETTINGS$discount_rate, ]
  cat("  cost per life year gained, by turnaround time:\n    ")
  cat(paste(sprintf("%gd %s", base$wgs_tat,
                    ifelse(is.na(base$cost_per_lyg), "--",
                           formatC(base$cost_per_lyg, format = "d", big.mark = ","))),
            collapse = "   "), "\n")

  # A ratio is only reported where WGS costs more and achieves more. Everywhere
  # else the verdict is the result, and the comparison rests on net monetary
  # benefit.
  other <- base[base$verdict != "costs more, gains more life years", ]
  if (nrow(other) > 0L) {
    cat("  a ratio says nothing at these turnaround times, because WGS is not\n")
    cat("  both more costly and more effective there:\n")
    for (v in unique(other$verdict)) {
      tats_v <- other$wgs_tat[other$verdict == v]
      cat(sprintf("    %s: %s\n", paste(paste0(tats_v, "d"), collapse = ", "), v))
    }
  }

  all_acq[[cfg]]   <- cea$acquisitions
  all_ratio[[cfg]] <- cea$ratios
  all_nmb[[cfg]]   <- cea$nmb
  all_break[[cfg]] <- cea$breakeven
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(do.call(rbind, all_acq),
                 file.path(out_dir, "cea_acquisitions_averted_all.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, all_ratio),
                 file.path(out_dir, "cea_cost_per_lyg_all.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, all_nmb),
                 file.path(out_dir, "cea_net_monetary_benefit_all.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, all_break),
                 file.path(out_dir, "cea_breakeven_price_all.csv"), row.names = FALSE)

cat("\nWritten to ", normalizePath(out_dir), "\n", sep = "")
