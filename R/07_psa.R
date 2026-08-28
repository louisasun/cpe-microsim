# =============================================================================
# CPE microsimulation: probabilistic sensitivity analysis with recalibration
# =============================================================================
#
# One draw is:
#
#   1. sample the twelve epidemiological parameters
#   2. recalibrate beta against that draw's parameter values, so that expected
#      hospital-onset incidence reproduces the configuration's target
#   3. simulate once at the accepted beta
#   4. apply all three detection methods, at every WGS turnaround time
#
# Step 2 is what distinguishes this from an analysis that holds beta fixed. With
# beta fixed, realised incidence drifts with the sampled parameters and the draws
# no longer describe the hospital the configuration is defined by. Recalibration
# holds the configuration fixed and lets the parameters vary within it, which is
# what the analysis is meant to do.
#
# Every random draw is made under an explicit seed, so results do not depend on
# how the work is divided across cores or machines, and a draw range can be run
# on its own and merged with others afterwards.
# =============================================================================


PSA_SEED_PARAMS        <- 1000000L   # parameter sampling
PSA_SEED_CALIBRATION   <- 2000000L   # calibration replicates, strided by draw
PSA_SEED_FINAL         <- 4000000L   # the draw's own simulation
PSA_SEED_DETERMINISTIC <- 6000000L   # simulations in a fixed-parameter run
PSA_SEED_COSTS         <- 0L         # cost sampling, in the analysis stage

PSA_TATS_DEFAULT <- c(3, 4, 5, 6, 7, 10, 14, 21)

DETECTION_SCHEMA <- c(
  "iteration", "wgs_tat", "method",
  "detection_rate", "preventable_ho_total", "preventable_infections",
  "preventable_deaths", "preventable_deaths_infected",
  "preventable_deaths_attributable", "mean_delay",
  "n_correctly_linked", "n_pseudo", "n_merged", "n_missed", "n_incorrectly_linked",
  "correctly_linked_duration_mean", "pseudo_duration_mean",
  "merged_duration_mean", "incorrectly_linked_duration_mean",
  "n_surges", "n_prolonged",
  PSA_PARAMETER_NAMES
)

CASE_COUNT_SCHEMA <- c("iteration", "n_co", "n_ho", "n_readm_c", "ho_rate", "n_tested")

CALIBRATION_SCHEMA <- c("iteration", "beta_start", "beta", "beta_ratio_to_start",
                        "target_rate", "calibrated_rate", "error",
                        "replicate_sd", "replicate_se", "assumed_elasticity",
                        "observed_elasticity", "n_steps",
                        "n_sims", "converged", "at_bracket", "realised_ho_rate")


# -----------------------------------------------------------------------------
# One draw
# -----------------------------------------------------------------------------

run_psa_draw <- function(i, base_params, config, tats,
                         cal_settings = CALIBRATION_SETTINGS,
                         det_params = DETECTION_PARAMS,
                         recalibrate = TRUE,
                         sample_parameters = TRUE,
                         elasticity = NULL) {

  # With sampling off, every iteration uses the base-case parameter values and
  # differs only in its random seed, so the spread across iterations is the
  # model's own stochastic variation rather than parameter uncertainty.
  p <- if (sample_parameters) {
    sample_psa_params(base_params, seed = PSA_SEED_PARAMS + i)
  } else {
    base_params
  }

  if (recalibrate) {
    seeds <- PSA_SEED_CALIBRATION + (i - 1L) * 1000L + seq_len(cal_settings$n_replicates)
    e <- if (is.null(elasticity)) config$elasticity else elasticity
    cal <- calibrate_beta(
      params = p, ho_target = config$ho_target, beta_start = config$beta,
      elasticity = e, seeds = seeds, settings = cal_settings
    )
    cal$assumed_elasticity <- e
    p$beta_direct <- cal$beta
  } else {
    cal <- list(beta = config$beta, mean_rate = NA_real_, error = NA_real_,
                sd_rate = NA_real_, se_rate = NA_real_,
                assumed_elasticity = NA_real_, observed_elasticity = NA_real_,
                n_steps = 0L, n_sims = 0L, converged = NA, at_bracket = FALSE)
  }

  # The draw's own simulation runs at an independent seed, so the linelist
  # carried forward played no part in accepting the beta. It costs one simulation
  # in about twenty-five.
  seed_base <- if (sample_parameters) PSA_SEED_FINAL else PSA_SEED_DETERMINISTIC
  sim <- run_simulation(p, seed = seed_base + i, verbose = FALSE)
  det <- run_detection_all_tats(sim$linelist, tats, det_params)

  list(iteration = i, params = p, calibration = cal,
       summary = sim$summary, detection = det, n_sims = cal$n_sims + 1L)
}


# -----------------------------------------------------------------------------
# Result extraction
# -----------------------------------------------------------------------------

extract_detection_rows <- function(draw, tats) {

  p <- draw$params
  # Excess-hazard fraction for this draw. Applied once, here, and never again
  # downstream.
  frac <- attributable_fraction(p$mort_i, p$mort_s)
  pvals <- p[PSA_PARAMETER_NAMES]

  rows <- vector("list", length(tats) * length(DETECTION_METHODS))
  k <- 0L

  for (tat in tats) {
    d <- draw$detection[[as.character(tat)]]
    for (m in DETECTION_METHODS) {
      r <- d[[m]]
      eff <- r$effectiveness; acc <- r$accuracy; trg <- r$triggers
      k <- k + 1L
      rows[[k]] <- data.frame(
        iteration = draw$iteration,
        wgs_tat = tat,
        method = m,
        detection_rate = eff$detection_rate,
        preventable_ho_total = eff$preventable_ho_total,
        preventable_infections = eff$preventable_infections,
        preventable_deaths = eff$preventable_deaths,
        preventable_deaths_infected = eff$preventable_deaths_infected,
        preventable_deaths_attributable = eff$preventable_deaths_infected * frac,
        mean_delay = eff$detection_delay_mean,
        n_correctly_linked = acc$n_correctly_linked,
        n_pseudo = acc$n_pseudo,
        n_merged = acc$n_merged,
        n_missed = acc$n_missed,
        n_incorrectly_linked = acc$n_incorrectly_linked,
        correctly_linked_duration_mean = acc$correctly_linked_duration_mean,
        pseudo_duration_mean = acc$pseudo_duration_mean,
        merged_duration_mean = acc$merged_duration_mean,
        incorrectly_linked_duration_mean = acc$incorrectly_linked_duration_mean,
        n_surges = trg$n_surges,
        n_prolonged = trg$n_prolonged,
        stringsAsFactors = FALSE
      )
      rows[[k]] <- cbind(rows[[k]], as.data.frame(pvals, stringsAsFactors = FALSE))
    }
  }

  do.call(rbind, rows)
}

extract_case_counts <- function(draw) {
  s <- draw$summary
  data.frame(
    iteration = draw$iteration,
    n_co = s$n_CO, n_ho = s$n_HO, n_readm_c = s$n_Readm_C,
    ho_rate = s$ho_rate, n_tested = s$n_CO + s$n_HO,
    stringsAsFactors = FALSE
  )
}

extract_calibration <- function(draw, config) {
  cal <- draw$calibration
  data.frame(
    iteration = draw$iteration,
    beta_start = config$beta,
    beta = cal$beta,
    beta_ratio_to_start = cal$beta / config$beta,
    target_rate = config$ho_target,
    calibrated_rate = cal$mean_rate,
    error = cal$error,
    replicate_sd = cal$sd_rate,
    replicate_se = cal$se_rate,
    assumed_elasticity = cal$assumed_elasticity,
    observed_elasticity = cal$observed_elasticity,
    n_steps = cal$n_steps,
    n_sims = cal$n_sims,
    converged = cal$converged,
    at_bracket = cal$at_bracket,
    realised_ho_rate = draw$summary$ho_rate,
    stringsAsFactors = FALSE
  )
}


# -----------------------------------------------------------------------------
# Driver
# -----------------------------------------------------------------------------

#' Run the probabilistic sensitivity analysis for one configuration.
#'
#' @param label        configuration label, e.g. "C1300_HO8"
#' @param n_draws      number of draws
#' @param draw_range   optional explicit draw indices, for splitting a run across
#'                     machines. Overrides n_draws.
#' @param tats         WGS turnaround times, days
#' @param recalibrate  recalibrate beta within each draw
#' @param n_cores      parallel workers. Draws are independent, so the work
#'                     divides cleanly; one core per draw is the natural unit.
run_psa <- function(label,
                    n_draws = 1000L,
                    draw_range = NULL,
                    tats = PSA_TATS_DEFAULT,
                    recalibrate = TRUE,
                    sample_parameters = TRUE,
                    elasticity = NULL,
                    cal_settings = CALIBRATION_SETTINGS,
                    strain = "contemporary",
                    sim_duration = MODEL_PARAMS$sim_duration,
                    n_cores = NULL,
                    verbose = TRUE) {

  if (!sample_parameters && recalibrate) {
    stop("Recalibration has nothing to do when the parameters are not sampled: ",
         "beta is already calibrated to this configuration.\n",
         "Set recalibrate = FALSE for a fixed-parameter run.", call. = FALSE)
  }

  config <- get_config(label)
  base_params <- build_params(
    census = config$census, n_wards = config$n_wards,
    beta_direct = config$beta, sim_duration = sim_duration, strain = strain
  )

  draws <- if (is.null(draw_range)) seq_len(n_draws) else draw_range

  if (is.null(n_cores)) {
    n_cores <- max(1L, parallel::detectCores() - 1L)
  }
  use_fork <- .Platform$OS.type != "windows" && n_cores > 1L

  if (verbose) {
    cat(strrep("=", 72), "\n")
    cat("  Probabilistic sensitivity analysis\n")
    cat(sprintf("  Configuration    %s: %d beds, %d wards, incidence target %g\n",
                label, as.integer(config$census), as.integer(config$n_wards),
                config$ho_target))
    cat(sprintf("  %-16s %d (indices %d to %d)\n",
                if (sample_parameters) "Draws" else "Iterations",
                length(draws), as.integer(min(draws)), as.integer(max(draws))))
    cat(sprintf("  Parameters       %s\n",
                if (sample_parameters) "sampled jointly on every draw"
                else "held at their base-case values"))
    cat(sprintf("  Turnaround times %s days\n", paste(tats, collapse = ", ")))
    cat(sprintf("  Recalibration    %s\n",
                if (recalibrate) sprintf(
                  "yes, tolerance %.0f%%, at most %d evaluations of %d replicates",
                  100 * cal_settings$tolerance, cal_settings$max_steps,
                  cal_settings$n_replicates) else "no, beta held at its base value"))
    cat(sprintf("  Workers          %d\n", n_cores))
    cat(strrep("=", 72), "\n\n")
  }

  t0 <- Sys.time()

  worker <- function(i) {
    tryCatch(
      run_psa_draw(i, base_params, config, tats, cal_settings,
                   DETECTION_PARAMS, recalibrate, sample_parameters, elasticity),
      error = function(e) structure(list(iteration = i, message = conditionMessage(e)),
                                    class = "psa_failure")
    )
  }

  results <- if (use_fork) {
    parallel::mclapply(draws, worker, mc.cores = n_cores, mc.set.seed = TRUE)
  } else {
    lapply(draws, worker)
  }

  failed <- vapply(results, function(r) {
    is.null(r) || inherits(r, "psa_failure") || inherits(r, "try-error") ||
      !is.list(r) || is.null(r$detection)
  }, logical(1))
  if (any(failed)) {
    first <- which(failed)[1]
    r <- results[[first]]
    msg <- if (inherits(r, "psa_failure")) {
      r$message
    } else if (inherits(r, "try-error")) {
      as.character(r)
    } else {
      "the worker returned nothing, which usually means it ran out of memory"
    }
    stop(sum(failed), " of ", length(draws), " draws failed. First failure was ",
         "draw ", draws[first], ": ", msg,
         "\nA partial run must not be used. Fix the cause and rerun.")
  }

  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  detection <- do.call(rbind, lapply(results, extract_detection_rows, tats = tats))
  case_counts <- do.call(rbind, lapply(results, extract_case_counts))
  calibration <- do.call(rbind, lapply(results, extract_calibration, config = config))

  detection <- detection[order(detection$iteration, detection$wgs_tat,
                               detection$method), ]

  if (!identical(names(detection), DETECTION_SCHEMA)) {
    stop("Detection columns do not match the expected schema.\n  got:      ",
         paste(names(detection), collapse = ", "), "\n  expected: ",
         paste(DETECTION_SCHEMA, collapse = ", "))
  }
  if (!identical(names(case_counts), CASE_COUNT_SCHEMA)) {
    stop("Case-count columns do not match the expected schema.")
  }
  expected_rows <- length(draws) * length(tats) * length(DETECTION_METHODS)
  if (nrow(detection) != expected_rows) {
    stop("Expected ", expected_rows, " detection rows, got ", nrow(detection), ".")
  }

  total_sims <- sum(vapply(results, function(r) r$n_sims, numeric(1)))

  if (verbose) {
    report_psa_run(calibration, config, elapsed, total_sims, recalibrate,
                   tol = cal_settings$tolerance, n_rep = cal_settings$n_replicates)
  }

  list(detection = detection, case_counts = case_counts, calibration = calibration,
       config = config, tats = tats, draws = draws, elapsed_mins = elapsed,
       total_simulations = total_sims, recalibrated = recalibrate,
       sampled_parameters = sample_parameters,
       cal_settings = cal_settings, strain = strain, sim_duration = sim_duration)
}


#' Fixed-parameter run across the configuration grid.
#'
#' Every iteration uses the base-case parameter values and the configuration's
#' calibrated beta, differing only in its random seed. The spread across
#' iterations is therefore the model's own stochastic variation.
#'
#' The output carries the same columns as a probabilistic run, so the same
#' analysis reads it. The twelve parameter columns are constant down the file,
#' which is what records the values the run used.
run_deterministic <- function(label, n_iterations = 500L, ...) {
  run_psa(label, n_draws = n_iterations, recalibrate = FALSE,
          sample_parameters = FALSE, ...)
}


#' A one-row record of how a run was configured and what it cost.
#'
#' Written alongside every run, so that a directory of outputs says what produced
#' it without reference to anything outside itself. Two runs of the same
#' configuration at different settings are then distinguishable after the fact.
psa_manifest <- function(psa) {
  cs <- psa$cal_settings
  data.frame(
    config          = psa$config$label,
    census          = psa$config$census,
    n_wards         = psa$config$n_wards,
    ho_target       = psa$config$ho_target,
    beta_start      = psa$config$beta,
    elasticity      = psa$config$elasticity,
    strain          = psa$strain,
    sim_duration    = psa$sim_duration,
    n_draws         = length(psa$draws),
    draw_first      = min(psa$draws),
    draw_last       = max(psa$draws),
    turnaround_days = paste(psa$tats, collapse = "|"),
    sampled_parameters = psa$sampled_parameters,
    recalibrated    = psa$recalibrated,
    tolerance       = cs$tolerance,
    n_replicates    = cs$n_replicates,
    max_steps       = cs$max_steps,
    use_secant      = isTRUE(cs$use_secant),
    secant_min_log_step = cs$secant_min_log_step,
    bracket_lo      = cs$bracket_lo,
    bracket_hi      = cs$bracket_hi,
    pct_converged   = 100 * mean(psa$calibration$converged),
    median_beta_ratio = stats::median(psa$calibration$beta_ratio_to_start),
    median_replicate_se = stats::median(psa$calibration$replicate_se /
                                        psa$calibration$calibrated_rate, na.rm = TRUE),
    assumed_elasticity  = psa$calibration$assumed_elasticity[1],
    observed_elasticity = stats::median(psa$calibration$observed_elasticity,
                                        na.rm = TRUE),
    total_simulations = psa$total_simulations,
    elapsed_mins    = psa$elapsed_mins,
    r_version       = paste(R.version$major, R.version$minor, sep = "."),
    run_at          = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    stringsAsFactors = FALSE
  )
}


report_psa_run <- function(calibration, config, elapsed, total_sims, recalibrate,
                           tol = CALIBRATION_SETTINGS$tolerance,
                           n_rep = CALIBRATION_SETTINGS$n_replicates) {
  hr <- calibration$realised_ho_rate
  target <- config$ho_target
  cat("\nRealised hospital-onset incidence across draws (target ", target, ")\n", sep = "")
  cat(sprintf("  mean %.2f   median %.2f   2.5%% %.2f   97.5%% %.2f\n",
              mean(hr), stats::median(hr),
              stats::quantile(hr, 0.025), stats::quantile(hr, 0.975)))
  cat(sprintf("  within 25%% of target: %.1f%% of draws\n",
              100 * mean(abs(hr - target) / target <= 0.25)))

  # A single simulation is itself highly variable, so realised incidence would
  # spread even if every beta were exact. That spread is the floor this
  # diagnostic can reach, and it is reported alongside so the two are not
  # confused. It is estimated from the replicate simulations the calibration
  # already ran, on a log-normal approximation.
  if (any(is.finite(calibration$replicate_sd))) {
    cv <- stats::median(calibration$replicate_sd / calibration$calibrated_rate,
                        na.rm = TRUE)
    if (is.finite(cv) && cv > 0) {
      s <- sqrt(log(1 + cv^2))
      med <- target / sqrt(1 + cv^2)
      cat(sprintf("  irreducible floor from single-run variation: %.2f to %.2f\n",
                  med * exp(-1.96 * s), med * exp(1.96 * s)))
      cat("  (the spread a perfectly calibrated set of draws would still show)\n")
    }
  }

  if (recalibrate) {
    cat("\nCalibration\n")
    cat(sprintf("  reached tolerance in %.1f%% of draws\n",
                100 * mean(calibration$converged)))
    cat(sprintf("  evaluations per draw: mean %.2f, maximum %d\n",
                mean(calibration$n_steps), as.integer(max(calibration$n_steps))))
    cat(sprintf("  beta relative to its base value: median %.3f, range %.3f to %.3f\n",
                stats::median(calibration$beta_ratio_to_start),
                min(calibration$beta_ratio_to_start),
                max(calibration$beta_ratio_to_start)))

    obs <- calibration$observed_elasticity
    obs <- obs[is.finite(obs)]
    if (length(obs) > 20L) {
      assumed <- calibration$assumed_elasticity[1]
      cat(sprintf("  elasticity assumed %.2f, observed median %.2f (IQR %.2f to %.2f)\n",
                  assumed, stats::median(obs),
                  stats::quantile(obs, 0.25), stats::quantile(obs, 0.75)))
      if (stats::median(obs) < 0.75 * assumed) {
        cat("  the assumed value is steeper than the draws exhibit, so every step\n")
        cat(sprintf("  under-corrects. Passing --elasticity %.1f would converge faster.\n",
                    stats::median(obs)))
      }
    }

    rel_se <- stats::median(calibration$replicate_se / calibration$calibrated_rate,
                            na.rm = TRUE)
    if (is.finite(rel_se)) {
      cat(sprintf("  standard error on the incidence beta was accepted on: %.1f%%\n",
                  100 * rel_se))
      if (rel_se > 0.5 * tol) {
        need <- ceiling(n_rep * (rel_se / (0.5 * tol))^2)
        cat(sprintf("  this is wide against a tolerance of %.0f%%. The search cannot\n",
                    100 * tol))
        cat(sprintf("  resolve what it cannot measure; about %d replicates would\n", need))
        cat("  bring the standard error to half the tolerance.\n")
      }
    }
    n_clamped <- sum(calibration$at_bracket)
    if (n_clamped > 0) {
      cat(sprintf("  %d draw(s) hit the beta bracket and may be under-calibrated\n",
                  n_clamped))
    }
  }

  cat(sprintf("\nSimulations: %s.  Elapsed: %.1f minutes.\n",
              format(as.integer(total_sims), big.mark = ","), elapsed))
}


#' Write the run outputs to a directory.
write_psa <- function(psa, dir, label, suffix = "") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  tag <- paste0(label, suffix)
  utils::write.csv(psa$detection,
                   file.path(dir, paste0("psa_iteration_detection_", tag, ".csv")),
                   row.names = FALSE)
  utils::write.csv(psa$case_counts,
                   file.path(dir, paste0("psa_iteration_case_counts_", tag, ".csv")),
                   row.names = FALSE)
  utils::write.csv(psa$calibration,
                   file.path(dir, paste0("psa_iteration_calibration_", tag, ".csv")),
                   row.names = FALSE)
  utils::write.csv(psa_manifest(psa),
                   file.path(dir, paste0("psa_run_manifest_", tag, ".csv")),
                   row.names = FALSE)
  invisible(dir)
}
