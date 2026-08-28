# =============================================================================
# Run the probabilistic sensitivity analysis for one configuration
# =============================================================================
#
# One configuration per invocation, so that a failure costs one run and not all
# of them. Draws are independent, so a run can also be split into ranges across
# machines and the outputs merged afterwards.
#
# From the cpe-microsim folder:
#
#   Rscript run/run_psa.R C1300_HO8
#   Rscript run/run_psa.R C1300_HO8 --draws 1-250 --cores 32
#   Rscript run/run_psa.R C700_HO5  --tolerance 0.10 --replicates 10 --steps 3
#   Rscript run/run_psa.R C1700_HO15 --no-recalibrate
#
# Options
#   --draws A-B      run draws A to B only. Default: 1 to 1000.
#   --cores N        parallel workers. Default: all cores but one.
#   --tolerance F    accept beta within this fraction of the target. Default 0.10.
#   --replicates N   simulations per calibration evaluation. Default 10.
#   --steps N        calibration evaluations per draw, at most. Default 4.
#   --elasticity X   assumed response of incidence to beta, used for the first
#                    correction. Default: the value for this hospital size from
#                    the calibrated grid. Measure it with run_elasticity_check.R.
#   --secant         re-estimate the elasticity within each draw, from its own
#                    two most recent evaluations. Worth using where the local
#                    response varies widely between draws, which
#                    run_elasticity_check.R will show as a wide interquartile
#                    range. A single assumed value cannot serve draws whose true
#                    slope differs by a factor of three.
#   --tats A,B,C     WGS turnaround times in days. Default 3,4,5,6,7,10,14,21.
#   --out DIR        output directory. Default outputs.
#   --no-recalibrate hold beta at its base value, for comparison.
#
# Outputs, one CSV each, tagged with the configuration and the draw range:
#   psa_iteration_detection_*    per draw, turnaround time and method
#   psa_iteration_case_counts_*  per draw, the case counts the costing needs
#   psa_iteration_calibration_*  per draw, the accepted beta and the search
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0L || args[1] %in% c("-h", "--help")) {
  cat("Usage: Rscript run/run_psa.R <CONFIG> [options]\n",
      "Run with a configuration label, for example C1300_HO8.\n",
      "See the header of this file for the options.\n", sep = "")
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
has_flag <- function(name) name %in% opts

if (!file.exists(file.path("R", "00_load.R"))) {
  stop("Run this from the cpe-microsim folder. Current working directory: ", getwd(),
       call. = FALSE)
}
source(file.path("R", "00_load.R"))

draw_range <- {
  v <- get_opt("--draws")
  if (is.null(v)) seq_len(1000L) else {
    p <- as.integer(strsplit(v, "[-:]")[[1]])
    if (length(p) != 2L || anyNA(p) || p[1] > p[2]) {
      stop("--draws must look like 1-250.", call. = FALSE)
    }
    p[1]:p[2]
  }
}

n_cores <- {
  v <- get_opt("--cores")
  if (is.null(v)) NULL else as.integer(v)
}

tats <- {
  v <- get_opt("--tats")
  if (is.null(v)) PSA_TATS_DEFAULT else as.numeric(strsplit(v, ",")[[1]])
}

cal <- CALIBRATION_SETTINGS
if (!is.null(get_opt("--tolerance")))  cal$tolerance    <- as.numeric(get_opt("--tolerance"))
if (!is.null(get_opt("--replicates"))) cal$n_replicates <- as.integer(get_opt("--replicates"))
if (!is.null(get_opt("--steps")))      cal$max_steps    <- as.integer(get_opt("--steps"))
if (has_flag("--secant"))              cal$use_secant   <- TRUE

out_dir <- get_opt("--out", "outputs")
recalibrate <- !has_flag("--no-recalibrate")
elasticity <- { v <- get_opt("--elasticity"); if (is.null(v)) NULL else as.numeric(v) }

suffix <- sprintf("_%d-%d%s", min(draw_range), max(draw_range),
                  if (recalibrate) "" else "_fixedbeta")

psa <- run_psa(label, draw_range = draw_range, tats = tats,
               recalibrate = recalibrate, cal_settings = cal,
               elasticity = elasticity, n_cores = n_cores, verbose = TRUE)

write_psa(psa, out_dir, label, suffix = suffix)

cat("\nWritten to ", normalizePath(out_dir), "\n", sep = "")
for (f in sort(list.files(out_dir, pattern = paste0(label, suffix, "\\.csv$")))) {
  cat("  ", f, "\n", sep = "")
}
