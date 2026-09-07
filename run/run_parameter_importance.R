# =============================================================================
# Which parameters account for the variation in the result, from the draws
# =============================================================================
#
# The one-way sensitivity analysis asks which parameter moves the result. For the
# cost parameters it answers cleanly, because they never touch the simulation.
# For the epidemiological parameters it cannot, because moving one of them on its
# own also moves realised incidence away from the configuration's target, and the
# swing then mixes the parameter's effect with the incidence change.
#
# This answers the same question from the probabilistic draws, where that
# difficulty does not arise: every draw records its twelve sampled values
# alongside its outcome, and beta was recalibrated within each draw, so incidence
# is held at the target throughout.
#
# It runs no simulations. It reads what run_psa.R and run_cea.R have written.
#
# From the cpe-microsim folder:
#
#   Rscript run/run_parameter_importance.R --tat 4
#   Rscript run/run_parameter_importance.R --tat 4 --in outputs --cea outputs/cea
#   Rscript run/run_parameter_importance.R --tat 4 --outcome lyg
#
# Options
#   --in DIR      probabilistic output. Default outputs.
#   --cea DIR     cost-effectiveness output. Default <in>/cea.
#   --out DIR     where to write. Default <cea>.
#   --outcome NM  delta_cost, lyg, delta_acquisitions or delta_deaths.
#                 Default delta_cost.
#   --tat T       turnaround time. Required. The ranking depends on it, so no
#                 default is supplied; the turnaround times available in the
#                 input are listed if it is omitted.
#   --configs A,B configurations. Default: whatever is present.
#
# Output: parameter_importance.csv, one row per parameter and configuration.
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
cea_dir <- get_opt("--cea", file.path(in_dir, "cea"))
out_dir <- get_opt("--out", cea_dir)
outcome <- get_opt("--outcome", "delta_cost")

if (!dir.exists(cea_dir)) {
  stop("Cost-effectiveness output not found: ", cea_dir,
       "\nRun run_cea.R first.", call. = FALSE)
}

draw_files <- list.files(cea_dir, pattern = "^cea_draws_.*\\.csv$", full.names = TRUE)
if (length(draw_files) == 0L) {
  stop("No per-draw cost-effectiveness output in ", normalizePath(cea_dir),
       "\nRun run_cea.R first.", call. = FALSE)
}

if (is.null(get_opt("--tat"))) {
  stop("--tat is required: give the turnaround time to report at, in days. ",
       "The ranking depends on it, so no default is supplied.", call. = FALSE)
}

config_of <- function(path) sub("\\.csv$", "", sub("^cea_draws_", "", basename(path)))
available <- unique(vapply(draw_files, config_of, character(1)))
wanted <- get_opt("--configs")
configs <- if (is.null(wanted)) available else trimws(strsplit(wanted, ",")[[1]])
missing <- setdiff(configs, available)
if (length(missing) > 0L) {
  stop("No draws for: ", paste(missing, collapse = ", "),
       "\nPresent: ", paste(available, collapse = ", "), call. = FALSE)
}

cat(strrep("=", 72), "\n")
cat("  Parameter importance, from the probabilistic draws\n")
cat("  Outcome:        ", outcome, "\n", sep = "")
cat("  Configurations: ", paste(configs, collapse = ", "), "\n", sep = "")
cat(strrep("=", 72), "\n")

results <- list()

for (cfg in configs) {
  draws <- utils::read.csv(file.path(cea_dir, paste0("cea_draws_", cfg, ".csv")),
                           stringsAsFactors = FALSE)

  det_files <- list.files(in_dir,
                          pattern = sprintf("^psa_iteration_detection_%s(_.*)?\\.csv$", cfg),
                          full.names = TRUE)
  if (length(det_files) == 0L) {
    cat("\n", cfg, ": no detection output found in ", in_dir, ", skipped\n", sep = "")
    next
  }
  det <- do.call(rbind, lapply(det_files, utils::read.csv, stringsAsFactors = FALSE))

  tt <- get_opt("--tat")
  tats <- sort(unique(draws$wgs_tat))
  tat <- as.numeric(tt)
  if (is.na(tat) || !(tat %in% tats)) {
    stop("--tat ", tt, " is not present in this input. Available: ",
         paste(tats, collapse = ", "), " days.")
  }

  imp <- tryCatch(
    psa_parameter_importance(det, draws, wgs_tat = tat, outcome = outcome),
    error = function(e) { cat("\n", cfg, ": ", conditionMessage(e), "\n", sep = ""); NULL }
  )
  if (is.null(imp)) next

  imp$config <- cfg
  results[[cfg]] <- imp

  cat("\n", strrep("-", 72), "\n", sep = "")
  cat(sprintf("%s, %s at %g days, %d draws\n", cfg, outcome, tat, imp$n_draws[1]))
  cat(sprintf("the twelve parameters together explain %.0f%% of the variation\n\n",
              100 * imp$model_r_squared[1]))
  print(imp[, c("parameter", "spearman", "std_coefficient", "contribution_pct")],
        row.names = FALSE, digits = 3)
}

if (length(results) == 0L) stop("Nothing to write.", call. = FALSE)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- do.call(rbind, results)
utils::write.csv(out, file.path(out_dir, "parameter_importance.csv"), row.names = FALSE)

cat("\n", strrep("=", 72), "\n", sep = "")
cat("  Written to ", file.path(normalizePath(out_dir, mustWork = FALSE),
                               "parameter_importance.csv"), "\n", sep = "")
cat("\n  The rank correlation and the standardised coefficient can disagree.\n")
cat("  Where they do, those parameters move together in their effect, and\n")
cat("  neither number on its own is the answer.\n")
cat(strrep("=", 72), "\n")
