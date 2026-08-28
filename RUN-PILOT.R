# =============================================================================
# CPE microsimulation: pilot run
# =============================================================================
#
# A short end-to-end run of one hospital configuration, from simulation through
# recalibration and detection to the cost-effectiveness analysis. It exists to
# measure how long the full analysis will take and to confirm that every stage
# works before a long job is submitted.
#
# THE ONE THING TO DO FIRST: set the working directory to the cpe-microsim folder.
#
#   setwd("<path to>/cpe-microsim")
#
# Then either paste this whole file into R, or:
#
#   source("RUN-PILOT.R")
#
# Nothing else is required. Only the base and parallel packages are used.
# Results are printed as they are produced and written to outputs/pilot.
#
# On a failure the script stops and says which stage failed and why. Send the
# console output and it can be diagnosed from that alone.
# =============================================================================


# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------

CONFIG      <- "C1300_HO8"   # the reference case
N_DRAWS     <- 100L          # draws in the pilot; the full analysis uses 1,000
TURNAROUNDS <- c(3, 4, 5, 6, 7, 10, 14, 21)

TOLERANCE   <- 0.10          # accept beta within this fraction of the target
REPLICATES  <- 30L           # simulations per calibration evaluation
MAX_STEPS   <- 4L            # calibration evaluations per draw

COMPARE_FIXED_BETA <- TRUE   # also run the same draws with beta held fixed, to
                             # show what recalibration changes
N_CORES     <- NULL          # NULL uses all cores but one
OUT_DIR     <- file.path("outputs", "pilot")

# Configurations the full analysis will cover, used only for the projection at
# the end.
FULL_CONFIGS <- c("C700_HO5", "C1300_HO8", "C1700_HO15")
FULL_DRAWS   <- 1000L


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

.stage_n <- 0L
stage <- function(what) {
  .stage_n <<- .stage_n + 1L
  cat("\n", strrep("=", 72), "\n", sep = "")
  cat(sprintf("  %d. %s\n", .stage_n, what))
  cat(strrep("=", 72), "\n")
  flush.console()
}

attempt <- function(what, expr) {
  tryCatch(expr, error = function(e) {
    cat("\n", strrep("!", 72), "\n", sep = "")
    cat("STOPPED while ", what, "\n\n", sep = "")
    cat(conditionMessage(e), "\n")
    cat(strrep("!", 72), "\n")
    stop("Pilot stopped: ", what, call. = FALSE)
  })
}

hms <- function(secs) {
  if (!is.finite(secs)) return("unknown")
  if (secs < 90) return(sprintf("%.0f seconds", secs))
  if (secs < 5400) return(sprintf("%.1f minutes", secs / 60))
  if (secs < 172800) return(sprintf("%.1f hours", secs / 3600))
  sprintf("%.1f days", secs / 86400)
}

show <- function(df) print(df, row.names = FALSE, digits = 5)

# Turnaround times down the rows, thresholds across the columns.
pivot <- function(d, value) {
  tats <- sort(unique(d$wgs_tat))
  ths  <- sort(unique(d$threshold))
  m <- matrix(NA_real_, length(tats), length(ths))
  for (i in seq_along(tats)) {
    for (j in seq_along(ths)) {
      v <- d[[value]][d$wgs_tat == tats[i] & d$threshold == ths[j]]
      if (length(v) > 0L) m[i, j] <- v[1]
    }
  }
  out <- as.data.frame(m)
  names(out) <- paste0("SGD_", formatC(ths, format = "d", big.mark = ""))
  cbind(data.frame(wgs_tat = tats), out)
}


# -----------------------------------------------------------------------------
stage("Environment")
# -----------------------------------------------------------------------------

cat("R version        ", R.version.string, "\n")
cat("Platform         ", R.version$platform, "\n")
cat("Working directory", getwd(), "\n")

n_detected <- suppressWarnings(parallel::detectCores())
if (!is.finite(n_detected) || n_detected < 1L) n_detected <- 1L
if (is.null(N_CORES)) N_CORES <- max(1L, n_detected - 1L)
can_fork <- .Platform$OS.type != "windows"

cat("Cores detected   ", n_detected, "\n")
cat("Workers to use   ", N_CORES,
    if (!can_fork) "  (Windows: draws run one at a time)" else "", "\n", sep = "")

if (!file.exists(file.path("R", "00_load.R"))) {
  stop("This is not the cpe-microsim folder. Set the working directory first:\n",
       '  setwd("<path to>/cpe-microsim")\n',
       "Current working directory: ", getwd(), call. = FALSE)
}

attempt("loading the model files", source(file.path("R", "00_load.R")))
cat("Model loaded.\n")

cal_settings <- CALIBRATION_SETTINGS
cal_settings$tolerance    <- TOLERANCE
cal_settings$max_steps    <- MAX_STEPS
cal_settings$n_replicates <- REPLICATES

cfg <- attempt("reading the configuration", get_config(CONFIG))
cat(sprintf("\nConfiguration    %s: %d beds, %d wards, incidence target %g per 10,000\n",
            CONFIG, as.integer(cfg$census), as.integer(cfg$n_wards), cfg$ho_target))
cat(sprintf("Calibrated beta  %.8f\n", cfg$beta))
cat(sprintf("Elasticity       %.2f  (d log incidence / d log beta)\n", cfg$elasticity))


# -----------------------------------------------------------------------------
stage("Timing one simulation")
# -----------------------------------------------------------------------------

base_params <- build_params(census = cfg$census, n_wards = cfg$n_wards,
                            beta_direct = cfg$beta)

cat("Running three three-year simulations...\n")
sim_times <- numeric(3)
sim <- NULL
for (i in 1:3) {
  tm <- system.time(sim <- attempt("running a simulation",
                                   run_simulation(base_params, seed = i)))
  sim_times[i] <- tm[["elapsed"]]
  cat(sprintf("  run %d: %6.2f s   CPE cases %5d   hospital-onset %5d   incidence %5.2f\n",
              i, sim_times[i], sim$summary$total_cpe_cases,
              sim$summary$n_HO, sim$summary$ho_rate))
}
t_sim <- stats::median(sim_times)
cat(sprintf("\nOne simulation: %.2f seconds.\n", t_sim))


# -----------------------------------------------------------------------------
stage("Timing detection")
# -----------------------------------------------------------------------------

cat(sprintf("Applying all three methods at %d turnaround times...\n",
            length(TURNAROUNDS)))
det_times <- numeric(3)
det <- NULL
for (i in 1:3) {
  tm <- system.time(det <- attempt("running detection",
                                   run_detection_all_tats(sim$linelist, TURNAROUNDS)))
  det_times[i] <- tm[["elapsed"]]
}
t_det <- stats::median(det_times)
cat(sprintf("Detection at all turnaround times: %.2f seconds.\n", t_det))

d3 <- det[[as.character(TURNAROUNDS[1])]]
cat(sprintf("\nAt a %d-day turnaround, of %d operational segments:\n",
            TURNAROUNDS[1], d3$n_segments))
for (m in DETECTION_METHODS) {
  e <- det[[as.character(TURNAROUNDS[1])]][[m]]$effectiveness
  cat(sprintf("  %-10s detected %5.1f%%   acquisitions averted %7.1f\n",
              m, 100 * e$detection_rate, e$preventable_ho_total))
}


# -----------------------------------------------------------------------------
stage("Timing one draw, with recalibration")
# -----------------------------------------------------------------------------

cat("Sampling parameters, recalibrating beta, simulating, detecting...\n")
tm <- system.time(one <- attempt("running one draw",
  run_psa_draw(1L, base_params, cfg, TURNAROUNDS, cal_settings)))
t_draw <- tm[["elapsed"]]

cal <- one$calibration
cat(sprintf("\n  evaluations used     %d of at most %d\n", cal$n_steps, MAX_STEPS))
cat(sprintf("  simulations used     %d\n", one$n_sims))
cat(sprintf("  beta                 %.8f  (%.3f times its base value)\n",
            cal$beta, cal$beta / cfg$beta))
cat(sprintf("  incidence achieved   %.2f against a target of %g  (%.1f%% off)\n",
            cal$mean_rate, cfg$ho_target, 100 * cal$error))
cat(sprintf("  tolerance reached    %s\n", if (isTRUE(cal$converged)) "yes" else "no"))
cat(sprintf("  realised incidence   %.2f in the draw's own simulation\n",
            one$summary$ho_rate))
cat(sprintf("\nOne draw: %s.\n", hms(t_draw)))

cat("\nThe search path for this draw:\n")
show(cal$search)


# -----------------------------------------------------------------------------
stage("What the pilot and the full analysis will cost")
# -----------------------------------------------------------------------------

sims_per_draw <- one$n_sims
per_draw <- sims_per_draw * t_sim + t_det

cat(sprintf("Simulations per draw   %d (estimated from the first draw)\n", sims_per_draw))
cat(sprintf("Seconds per draw       %.1f\n", per_draw))

cat(sprintf("\nPilot: %d draws on %d workers, about %s.\n",
            N_DRAWS, N_CORES, hms(N_DRAWS * per_draw / N_CORES)))

full_draws_total <- length(FULL_CONFIGS) * FULL_DRAWS
cat(sprintf("\nFull analysis: %d configurations x %d draws = %s simulations.\n",
            length(FULL_CONFIGS), FULL_DRAWS,
            format(full_draws_total * sims_per_draw, big.mark = ",")))
proj <- data.frame(
  workers = c(1, 8, 32, 64, 128, 224, 512),
  wall_clock = vapply(c(1, 8, 32, 64, 128, 224, 512), function(w)
    hms(full_draws_total * per_draw / w), character(1)),
  stringsAsFactors = FALSE
)
show(proj)
cat("\nDraws are independent, so this scales almost linearly until there are\n")
cat("more workers than draws.\n")


# -----------------------------------------------------------------------------
stage(sprintf("Running %d draws with recalibration", N_DRAWS))
# -----------------------------------------------------------------------------

t0 <- Sys.time()
psa <- attempt("running the probabilistic analysis",
  run_psa(CONFIG, n_draws = N_DRAWS, tats = TURNAROUNDS, recalibrate = TRUE,
          cal_settings = cal_settings, n_cores = N_CORES, verbose = TRUE))
cat(sprintf("\nMeasured: %s for %d draws on %d workers.\n",
            hms(as.numeric(difftime(Sys.time(), t0, units = "secs"))),
            N_DRAWS, N_CORES))


# -----------------------------------------------------------------------------
if (COMPARE_FIXED_BETA) {
stage("The same draws with beta held fixed")
# -----------------------------------------------------------------------------

fixed <- attempt("running the fixed-beta comparison",
  run_psa(CONFIG, n_draws = N_DRAWS, tats = TURNAROUNDS, recalibrate = FALSE,
          n_cores = N_CORES, verbose = FALSE))

a <- psa$calibration$realised_ho_rate
b <- fixed$calibration$realised_ho_rate
cmp <- data.frame(
  beta = c("recalibrated per draw", "held at its base value"),
  mean = c(mean(a), mean(b)),
  median = c(stats::median(a), stats::median(b)),
  q2.5 = c(stats::quantile(a, 0.025), stats::quantile(b, 0.025)),
  q97.5 = c(stats::quantile(a, 0.975), stats::quantile(b, 0.975)),
  within_25pct = c(100 * mean(abs(a - cfg$ho_target) / cfg$ho_target <= 0.25),
                   100 * mean(abs(b - cfg$ho_target) / cfg$ho_target <= 0.25)),
  stringsAsFactors = FALSE
)
cat(sprintf("Realised hospital-onset incidence, target %g per 10,000 patient-days\n\n",
            cfg$ho_target))
show(cmp)
}


# -----------------------------------------------------------------------------
stage("Cost-effectiveness analysis")
# -----------------------------------------------------------------------------

cea <- attempt("running the cost-effectiveness analysis",
  run_cea(psa$detection, psa$case_counts, config = CONFIG,
          comparator = "strategy1"))

base <- cea$ratios[cea$ratios$remaining_le == CEA_SETTINGS$base_le &
                   cea$ratios$discount_rate == CEA_SETTINGS$discount_rate, ]

cat("Acquisitions averted over three years, mean across draws\n\n")
show(cea$acquisitions[, c("arm", "wgs_tat", "acquisitions_averted_mean",
                          "acquisitions_averted_q025", "acquisitions_averted_q975")])

cat("\n\nCost per life year gained, WGS against Strategy 1\n")
cat(sprintf("(%d-year remaining life expectancy, %.1f%% discount rate, SGD)\n\n",
            CEA_SETTINGS$base_le, 100 * CEA_SETTINGS$discount_rate))
show(base[, c("wgs_tat", "delta_cost_mean", "delta_acquisitions_mean",
              "delta_deaths_mean", "lyg_mean", "cost_per_lyg")])

nmb <- cea$nmb[cea$nmb$remaining_le == CEA_SETTINGS$base_le &
               cea$nmb$discount_rate == CEA_SETTINGS$discount_rate, ]

cat("\n\nExpected net monetary benefit, SGD\n\n")
show(pivot(nmb, "nmb_mean"))

cat("\n\nProportion of draws with positive net monetary benefit, %\n")
cat("(50% or above is taken as supporting adoption)\n\n")
show(pivot(nmb, "pct_positive"))


# -----------------------------------------------------------------------------
stage("What the full analysis will cost, measured")
# -----------------------------------------------------------------------------

measured_sims <- mean(psa$calibration$n_sims) + 1
measured_secs <- psa$elapsed_mins * 60 * N_CORES / N_DRAWS

cat(sprintf("From the %d draws just run:\n\n", N_DRAWS))
cat(sprintf("  simulations per draw   mean %.1f, range %d to %d\n",
            measured_sims, min(psa$calibration$n_sims) + 1L,
            max(psa$calibration$n_sims) + 1L))
cat(sprintf("  worker-seconds per draw %.1f\n", measured_secs))
cat(sprintf("  calibration reached tolerance in %.0f%% of draws\n",
            100 * mean(psa$calibration$converged)))

cat(sprintf("\nFull analysis: %d configurations x %d draws.\n",
            length(FULL_CONFIGS), FULL_DRAWS))
total <- length(FULL_CONFIGS) * FULL_DRAWS * measured_secs
cat(sprintf("Total work: %s of worker time.\n\n", hms(total)))
show(data.frame(
  workers = c(1, 8, 32, 64, 128, 224, 512),
  wall_clock = vapply(c(1, 8, 32, 64, 128, 224, 512),
                      function(w) hms(total / w), character(1)),
  stringsAsFactors = FALSE
))

cat("\nTo lower it further, in order of effect:\n")
cat(sprintf("  fewer replicates per evaluation (now %d) scales the cost directly\n",
            REPLICATES))
cat(sprintf("  a wider tolerance (now %.0f%%) lowers the evaluations per draw\n",
            100 * TOLERANCE))
cat(sprintf("  fewer turnaround times (now %d) affects only the detection stage\n",
            length(TURNAROUNDS)))


# -----------------------------------------------------------------------------
stage("Writing outputs")
# -----------------------------------------------------------------------------

attempt("writing the analysis outputs", {
  write_psa(psa, OUT_DIR, CONFIG, suffix = "_pilot")
  write_cea(cea, OUT_DIR, paste0(CONFIG, "_pilot"))
})

for (f in sort(list.files(OUT_DIR, pattern = "\\.csv$"))) {
  cat("  ", file.path(OUT_DIR, f), "\n", sep = "")
}

cat("\n", strrep("=", 72), "\n", sep = "")
cat("  Pilot complete. Every stage ran end to end.\n")
cat(strrep("=", 72), "\n")
