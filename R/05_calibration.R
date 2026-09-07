# =============================================================================
# CPE microsimulation: transmission parameter calibration
# =============================================================================
#
# Beta is the one model parameter with no external estimate. It is set so that
# mean realised hospital-onset incidence reproduces the incidence the hospital
# configuration is defined by.
#
# In probabilistic analysis the parameters that determine transmission are
# themselves sampled, so a beta calibrated at the base case no longer reproduces
# the target once those parameters move. Beta is therefore recalibrated within
# each draw, against that draw's own parameter values.
#
# THE SEARCH
#
# Incidence responds steeply to beta. Across the calibrated configuration grid, a
# five-fold change in incidence follows from a change in beta of about a third,
# an elasticity of d log(incidence) / d log(beta) of roughly six. Bisection is
# poorly suited to that shape: it ignores the gradient and spends its evaluations
# halving an interval that is already narrow in beta but wide in incidence.
#
# The search here is a secant method on log(incidence) against log(beta). The
# first step uses the elasticity estimated from the calibrated grid for that
# hospital size; every step after uses the elasticity measured from the two most
# recent evaluations, so the search adapts to the draw's own parameter values.
#
# COMMON RANDOM NUMBERS
#
# Every evaluation within a draw uses the same set of simulation seeds. The
# stochastic error is then shared across evaluations and largely cancels in the
# comparison between them, so the search follows the underlying relationship
# rather than the noise, and far fewer replicates are needed than would be
# required to estimate each incidence to the same precision independently.
#
# TOLERANCE
#
# The tolerance is a property of each draw, not of the analysis. A residual error
# of t in incidence corresponds to an error of about t / 6 in beta, and that error
# is unbiased across draws: it adds a little spread to the posterior and does not
# shift it. The base-case calibration, where one beta produces every reported
# deterministic result, is held to a tighter tolerance than is needed here.
# =============================================================================


CALIBRATION_SETTINGS <- list(

  # Accept when mean realised incidence is within this fraction of the target
  tolerance = 0.10,

  # Evaluations of the incidence at a candidate beta, per draw.
  # This default is the value used for the results reported with this model, and
  # every run records its own value in the manifest.
  max_steps = 12L,

  # Replicate simulations per evaluation.
  #
  # This is the setting that decides whether the tolerance can be met at all.
  # Realised incidence varies widely between replicate simulations at the same
  # beta and the same parameters, with a coefficient of variation around 50% at
  # the reference case, so the standard error of the mean over n replicates is
  # roughly 50 / sqrt(n) per cent. Ten replicates leave a standard error near
  # 16%, wider than the tolerance itself, and the search then has nothing to
  # steer on. Thirty brings it to about 9%.
  #
  # Every run reports the standard error it actually achieved, so this can be
  # set from the data rather than from that estimate.
  n_replicates = 30L,

  # Re-estimate the elasticity from the two most recent evaluations, rather than
  # holding the prior estimate.
  #
  # Off by default. The prior comes from the calibrated grid and is stable; a
  # two-point estimate divides one noisy difference by another and is not. It
  # varied between 3.6 and 7.3 within a single draw and turned a converging
  # search into an overshoot. Holding the prior instead gives
  # geometric convergence, because the prior sits at the upper end of the
  # observed range and a slope that is too steep under-corrects rather than
  # overshooting.
  use_secant = FALSE,

  # If the secant is used, the slope it produces is confined to this range, and
  # is only trusted when the preceding step changed beta by at least this much on
  # the log scale. About 5%: below that the estimate is mostly noise.
  slope_bounds = c(3, 12),
  secant_min_log_step = 0.05,

  # A single step may not change beta by more than this factor, in either
  # direction. Guards against a large jump when the first elasticity estimate is
  # poor for the draw at hand.
  max_step_factor = 1.6,

  # Beta is confined to this multiple of the configuration's calibrated value.
  # Given the elasticity, this range covers incidence from roughly a fortieth to
  # forty times the target.
  bracket_lo = 0.4,
  bracket_hi = 2.5
)


#' Mean realised incidence at one candidate beta, over a fixed replicate set.
#'
#' @param keep_linelist return the linelist from the first replicate.
evaluate_beta <- function(params, beta, seeds, keep_linelist = FALSE) {
  p <- params
  p$beta_direct <- beta

  rates <- numeric(length(seeds))
  linelist <- NULL

  for (k in seq_along(seeds)) {
    sim <- run_simulation(p, seed = seeds[k], verbose = FALSE)
    rates[k] <- sim$summary$ho_rate
    if (keep_linelist && k == 1L) linelist <- sim$linelist
  }

  list(beta = beta, mean_rate = mean(rates), sd_rate = stats::sd(rates),
       rates = rates, linelist = linelist)
}


#' Recalibrate beta for one parameter set.
#'
#' @param params      the draw's parameter set
#' @param ho_target   incidence target, per 10,000 patient-days
#' @param beta_start  starting beta, normally the configuration's calibrated value
#' @param elasticity  prior elasticity of incidence with respect to beta
#' @param seeds       simulation seeds, shared across every evaluation
#' @param settings    CALIBRATION_SETTINGS, or a modified copy
#'
#' @return the accepted beta, the incidence it achieves, the number of
#'   evaluations used, whether the tolerance was met, and the full search path.
calibrate_beta <- function(params, ho_target, beta_start, elasticity, seeds,
                           settings = CALIBRATION_SETTINGS) {

  beta_lo <- beta_start * settings$bracket_lo
  beta_hi <- beta_start * settings$bracket_hi

  beta <- beta_start
  slope <- elasticity
  path <- list()
  best <- NULL

  for (step in seq_len(settings$max_steps)) {

    ev <- evaluate_beta(params, beta, seeds)
    err <- (ev$mean_rate - ho_target) / ho_target
    se <- ev$sd_rate / sqrt(length(seeds))
    path[[step]] <- data.frame(step = step, beta = beta, rate = ev$mean_rate,
                               error = err, se_rate = se, elasticity = slope)

    if (is.null(best) || abs(err) < abs(best$error)) {
      best <- list(beta = beta, rate = ev$mean_rate, error = err, step = step,
                   sd_rate = ev$sd_rate, se_rate = se)
    }

    if (abs(err) <= settings$tolerance) break
    if (step == settings$max_steps) break

    # Optionally re-estimate the elasticity from the two most recent evaluations.
    # Off by default: a two-point estimate divides one noisy difference by
    # another, and holding the prior converges more reliably.
    # The slope estimate divides a difference in log incidence by a difference in
    # log beta. The numerator is subject to the replicate standard error; the
    # denominator is whatever the last step happened to be. Where that step was
    # small the ratio is dominated by noise, so the prior is kept instead. The
    # guard makes the secant usable. Without it, a nearly converged draw produces
    # a slope far from the true value, because the two points it is estimated
    # from are almost identical.
    if (isTRUE(settings$use_secant) && step >= 2L) {
      b1 <- path[[step - 1L]]$beta; r1 <- path[[step - 1L]]$rate
      b2 <- beta;                   r2 <- ev$mean_rate
      if (r1 > 0 && r2 > 0 && abs(log(b2 / b1)) >= settings$secant_min_log_step) {
        s <- log(r2 / r1) / log(b2 / b1)
        if (is.finite(s)) {
          slope <- min(max(s, settings$slope_bounds[1]), settings$slope_bounds[2])
        }
      }
    }

    # Secant step on the log-log scale.
    factor <- if (ev$mean_rate <= 0) {
      settings$max_step_factor
    } else {
      (ho_target / ev$mean_rate)^(1 / slope)
    }
    factor <- min(max(factor, 1 / settings$max_step_factor), settings$max_step_factor)

    beta_next <- min(max(beta * factor, beta_lo), beta_hi)
    if (abs(beta_next - beta) / beta < 1e-6) break
    beta <- beta_next
  }

  search <- do.call(rbind, path)

  # The elasticity the draw actually exhibited, from its two most widely
  # separated evaluations. This is the quantity the search assumes, measured
  # after the fact, so a systematic gap between the two shows up in the output
  # rather than having to be inferred from how far the misses landed.
  observed <- NA_real_
  if (nrow(search) >= 2L) {
    i <- which.min(search$beta); j <- which.max(search$beta)
    if (i != j && search$rate[i] > 0 && search$rate[j] > 0) {
      s <- log(search$rate[j] / search$rate[i]) / log(search$beta[j] / search$beta[i])
      if (is.finite(s)) observed <- s
    }
  }

  list(
    beta        = best$beta,
    observed_elasticity = observed,
    mean_rate   = best$rate,
    error       = best$error,
    sd_rate     = best$sd_rate,
    # Standard error of the incidence estimate the beta was accepted on. Where
    # this exceeds the tolerance, the search cannot resolve the tolerance and the
    # replicate count is what limits the calibration, not the number of steps.
    se_rate     = best$se_rate,
    n_steps     = nrow(search),
    n_sims      = nrow(search) * length(seeds),
    converged   = abs(best$error) <= settings$tolerance,
    at_bracket  = isTRUE(all.equal(best$beta, beta_lo)) ||
                  isTRUE(all.equal(best$beta, beta_hi)),
    search      = search
  )
}
