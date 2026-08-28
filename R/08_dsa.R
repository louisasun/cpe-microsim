# =============================================================================
# CPE microsimulation: one-way deterministic sensitivity analysis
# =============================================================================
#
# Each parameter is moved on its own to a low and a high value, with everything
# else held at its base case, and the change in the result is recorded. Ranking
# parameters by that change is the tornado analysis.
#
# THIS ANSWERS A DIFFERENT QUESTION FROM THE PROBABILISTIC ANALYSIS, AND NEITHER
# SUBSTITUTES FOR THE OTHER.
#
#   Probabilistic   every parameter varies at once, across many draws. Gives the
#                   spread of the result and the probability of a decision.
#   One-way         one parameter varies at a time. Gives which parameter the
#                   result depends on, which the probabilistic analysis does not
#                   show directly because every parameter moved at once.
#
# THE RANGES ARE THE SAME UNCERTAINTY STATED TWO WAYS. Low and high are the
# 2.5th and 97.5th percentiles of the distribution the probabilistic analysis
# samples from, so the two analyses rest on one set of assumptions rather than
# two. A parameter's range is therefore not an arbitrary plus or minus.
#
# TWO GROUPS OF PARAMETER, AT VERY DIFFERENT COST
#
#   Cost parameters          enter only the costing, so the existing simulation
#                            output is simply re-costed. No simulation runs.
#   Epidemiological          change the transmission dynamics, so each value
#                            needs its own simulations.
#
# The epidemiological arm uses the same simulation seeds at every parameter
# value, so the stochastic error is shared and largely cancels in the comparison
# between them. Without that, a parameter's apparent swing would be mostly noise.
# =============================================================================


#' Low and high values for every parameter, from the distribution the
#' probabilistic analysis samples.
dsa_ranges <- function(probability = 0.025) {

  rows <- list()

  for (nm in names(COST_DISTRIBUTIONS)) {
    d <- COST_DISTRIBUTIONS[[nm]]
    rows[[length(rows) + 1L]] <- data.frame(
      parameter = nm, group = "cost",
      base = exp(d$mu + d$sigma^2 / 2),
      low  = stats::qlnorm(probability, d$mu, d$sigma),
      high = stats::qlnorm(1 - probability, d$mu, d$sigma),
      stringsAsFactors = FALSE
    )
  }

  for (nm in names(PSA_DISTRIBUTIONS)) {
    d <- PSA_DISTRIBUTIONS[[nm]]
    q <- if (d$type == "beta") {
      c(stats::qbeta(probability, d$shape1, d$shape2),
        stats::qbeta(1 - probability, d$shape1, d$shape2))
    } else {
      c(stats::qgamma(probability, shape = d$shape, rate = d$rate),
        stats::qgamma(1 - probability, shape = d$shape, rate = d$rate))
    }
    rows[[length(rows) + 1L]] <- data.frame(
      parameter = nm, group = "epidemiological",
      base = d$mean, low = q[1], high = q[2],
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, rows)
}


# -----------------------------------------------------------------------------
# Result summary at one set of inputs
# -----------------------------------------------------------------------------

#' Mean incremental cost, acquisitions, deaths and cost per life year gained,
#' for every turnaround time.
dsa_summarise <- function(detection, n_tested, costs, comparator, settings) {

  tats <- sort(unique(detection$wgs_tat))
  iters <- sort(unique(detection$iteration))
  n <- length(iters)

  block <- function(method, tat) {
    b <- detection[detection$method == method & detection$wgs_tat == tat, ]
    b[match(iters, b$iteration), ]
  }

  arm_cost <- function(b, is_wgs) {
    vapply(seq_len(n), function(j) net_cost(b[j, ], costs, n_tested[j], is_wgs),
           numeric(1))
  }

  comp <- block(comparator, tats[1])
  comp_cost <- mean(arm_cost(comp, FALSE))
  comp_acq <- mean(comp$preventable_ho_total)
  comp_deaths <- mean(comp$preventable_deaths_attributable)

  dfc <- horizon_discount_factor(settings$horizon_years, settings$discount_rate)
  annuity <- discounted_life_years(settings$base_le, settings$discount_rate)

  rows <- lapply(tats, function(tat) {
    w <- block("wgs", tat)
    d_cost <- (mean(arm_cost(w, TRUE)) - comp_cost) * dfc
    d_deaths <- mean(w$preventable_deaths_attributable) - comp_deaths
    lyg <- d_deaths * annuity
    data.frame(
      wgs_tat = tat,
      delta_cost = d_cost,
      delta_acquisitions = mean(w$preventable_ho_total) - comp_acq,
      delta_deaths = d_deaths,
      lyg = lyg,
      cost_per_lyg = if (lyg > 0) d_cost / lyg else NA_real_,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}


# -----------------------------------------------------------------------------
# Cost parameters: re-cost the existing output
# -----------------------------------------------------------------------------

dsa_cost_arm <- function(detection, case_counts, config, ranges,
                         comparator = "strategy1", settings = CEA_SETTINGS) {

  iters <- sort(unique(detection$iteration))
  cc <- case_counts[match(iters, case_counts$iteration), ]
  n_tested <- cc$n_co + cc$n_ho

  base_costs <- mean_costs()
  rows <- list()

  base <- dsa_summarise(detection, n_tested, base_costs, comparator, settings)
  base$parameter <- "base case"; base$group <- "base"; base$level <- "base"
  base$value <- NA_real_
  rows[[1L]] <- base

  cost_params <- ranges[ranges$group == "cost", ]
  for (r in seq_len(nrow(cost_params))) {
    p <- cost_params[r, ]
    for (lvl in c("low", "high")) {
      k <- base_costs
      k[[p$parameter]] <- p[[lvl]]
      s <- dsa_summarise(detection, n_tested, k, comparator, settings)
      s$parameter <- p$parameter; s$group <- "cost"; s$level <- lvl
      s$value <- p[[lvl]]
      rows[[length(rows) + 1L]] <- s
    }
  }

  out <- do.call(rbind, rows)
  out$config <- config
  out
}


# -----------------------------------------------------------------------------
# Epidemiological parameters: re-simulate at each value
# -----------------------------------------------------------------------------

#' @param recalibrate  hold realised incidence at the configuration's target by
#'   recalibrating beta at each parameter value. Off by default, which is the
#'   conventional form: the reported swing then includes the parameter's effect
#'   on incidence. With it on, the swing is the parameter's effect at fixed
#'   incidence. The two answer different questions and the choice is recorded in
#'   the output.
dsa_epi_arm <- function(config, ranges, n_iterations = 200L,
                        tats = PSA_TATS_DEFAULT,
                        comparator = "strategy1",
                        settings = CEA_SETTINGS,
                        cal_settings = CALIBRATION_SETTINGS,
                        recalibrate = FALSE,
                        strain = "contemporary",
                        sim_duration = MODEL_PARAMS$sim_duration,
                        n_cores = NULL, verbose = TRUE) {

  cfg <- get_config(config)
  base_params <- build_params(census = cfg$census, n_wards = cfg$n_wards,
                              beta_direct = cfg$beta, sim_duration = sim_duration,
                              strain = strain)

  if (is.null(n_cores)) n_cores <- max(1L, parallel::detectCores() - 1L)
  use_fork <- .Platform$OS.type != "windows" && n_cores > 1L

  # The same seeds at every parameter value, so the stochastic error is shared.
  seeds <- PSA_SEED_DETERMINISTIC + seq_len(n_iterations)
  cal_seeds <- PSA_SEED_CALIBRATION + seq_len(cal_settings$n_replicates)

  one_setting <- function(params) {
    beta_used <- params$beta_direct
    if (recalibrate) {
      cal <- calibrate_beta(params, cfg$ho_target, cfg$beta, cfg$elasticity,
                            seeds = cal_seeds, settings = cal_settings)
      params$beta_direct <- cal$beta
      beta_used <- cal$beta
    }
    runner <- function(s) {
      sim <- run_simulation(params, seed = s, verbose = FALSE)
      det <- run_detection_all_tats(sim$linelist, tats)
      list(summary = sim$summary,
           detection = det,
           params = params)
    }
    res <- if (use_fork) {
      parallel::mclapply(seeds, runner, mc.cores = n_cores, mc.set.seed = TRUE)
    } else {
      lapply(seeds, runner)
    }
    if (any(vapply(res, function(r) is.null(r) || !is.list(r), logical(1)))) {
      stop("A simulation failed during the sensitivity analysis.")
    }
    draws <- lapply(seq_along(res), function(j) {
      list(iteration = j, params = res[[j]]$params,
           detection = res[[j]]$detection, summary = res[[j]]$summary)
    })
    det <- do.call(rbind, lapply(draws, extract_detection_rows, tats = tats))
    cc <- do.call(rbind, lapply(draws, extract_case_counts))
    list(detection = det, n_tested = cc$n_co + cc$n_ho,
         ho_rate = mean(cc$ho_rate), beta = beta_used)
  }

  base_costs <- mean_costs()
  rows <- list()

  if (verbose) cat("    base case\n")
  b <- one_setting(base_params)
  s <- dsa_summarise(b$detection, b$n_tested, base_costs, comparator, settings)
  s$parameter <- "base case"; s$group <- "base"; s$level <- "base"
  s$value <- NA_real_; s$realised_incidence <- b$ho_rate; s$beta <- b$beta
  rows[[1L]] <- s

  epi <- ranges[ranges$group == "epidemiological", ]
  for (r in seq_len(nrow(epi))) {
    p <- epi[r, ]
    for (lvl in c("low", "high")) {
      if (verbose) cat(sprintf("    %-18s %s\n", p$parameter, lvl))
      flush.console()
      pp <- base_params
      pp[[p$parameter]] <- p[[lvl]]
      v <- one_setting(pp)
      s <- dsa_summarise(v$detection, v$n_tested, base_costs, comparator, settings)
      s$parameter <- p$parameter; s$group <- "epidemiological"; s$level <- lvl
      s$value <- p[[lvl]]; s$realised_incidence <- v$ho_rate; s$beta <- v$beta
      rows[[length(rows) + 1L]] <- s
    }
  }

  out <- do.call(rbind, rows)
  out$config <- config
  out$recalibrated <- recalibrate
  out
}


# -----------------------------------------------------------------------------
# Tornado
# -----------------------------------------------------------------------------

#' Rank parameters by how far they move the result between their low and high
#' values, at one turnaround time.
dsa_tornado <- function(dsa, wgs_tat, outcome = "cost_per_lyg") {

  d <- dsa[dsa$wgs_tat == wgs_tat, ]
  base <- d[[outcome]][d$level == "base"][1]

  params <- setdiff(unique(d$parameter), "base case")
  rows <- lapply(params, function(p) {
    lo <- d[[outcome]][d$parameter == p & d$level == "low"][1]
    hi <- d[[outcome]][d$parameter == p & d$level == "high"][1]
    data.frame(
      config = d$config[1], wgs_tat = wgs_tat, outcome = outcome,
      parameter = p,
      group = d$group[d$parameter == p][1],
      base = base, at_low = lo, at_high = hi,
      swing = abs(hi - lo),
      swing_pct_of_base = if (is.finite(base) && base != 0) {
        100 * abs(hi - lo) / abs(base)
      } else NA_real_,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  out[order(-out$swing), ]
}


# -----------------------------------------------------------------------------
# Parameter importance from the probabilistic draws
# -----------------------------------------------------------------------------
#
# The one-way analysis asks which parameter moves the result. For the
# epidemiological parameters it cannot answer cleanly, because moving one of them
# on its own also moves realised incidence away from the configuration's target,
# and the swing then mixes the two.
#
# The probabilistic draws answer the same question without that difficulty. Every
# draw records the twelve sampled values alongside its outcome, and beta was
# recalibrated within each draw, so incidence is held at the target throughout.
# Regressing the outcome on the parameters across draws gives each parameter's
# contribution.
#
# Two measures are reported because they can disagree. The rank correlation is
# robust and makes no assumption about form. The standardised regression
# coefficient holds the other parameters constant, so it separates a parameter
# that acts from one that merely travels with another. Where they disagree, the
# parameters concerned are correlated in their effect and neither number alone
# should be read as the answer.

psa_parameter_importance <- function(detection, cea_draws, wgs_tat,
                                     outcome = c("delta_cost", "lyg",
                                                 "delta_acquisitions", "delta_deaths")) {

  outcome <- match.arg(outcome)

  d <- cea_draws[cea_draws$wgs_tat == wgs_tat, ]
  if (nrow(d) == 0L) {
    stop("No draws at turnaround ", wgs_tat, " in the cost-effectiveness output.")
  }

  # Parameter values are constant within a draw, so any single row per draw does.
  p <- detection[detection$wgs_tat == wgs_tat & detection$method == "wgs", ]
  p <- p[match(d$iteration, p$iteration), ]
  if (anyNA(p$iteration)) {
    stop("The detection table and the cost-effectiveness draws do not line up.")
  }

  y <- d[[outcome]]
  X <- as.matrix(p[, PSA_PARAMETER_NAMES])

  keep <- apply(X, 2, function(x) stats::sd(x) > 0)
  if (!any(keep)) {
    stop("No parameter varies across these draws. This looks like a ",
         "fixed-parameter run, where parameter importance has no meaning.")
  }
  X <- X[, keep, drop = FALSE]

  z <- scale(X)
  fit <- stats::lm(scale(y) ~ z)
  beta_std <- stats::coef(fit)[-1]
  names(beta_std) <- colnames(X)

  spearman <- apply(X, 2, function(x) stats::cor(x, y, method = "spearman"))

  out <- data.frame(
    parameter = colnames(X),
    spearman = as.numeric(spearman),
    std_coefficient = as.numeric(beta_std),
    contribution_pct = 100 * as.numeric(beta_std)^2 / sum(as.numeric(beta_std)^2),
    stringsAsFactors = FALSE
  )
  out$outcome <- outcome
  out$wgs_tat <- wgs_tat
  out$n_draws <- nrow(d)
  out$model_r_squared <- summary(fit)$r.squared

  out[order(-abs(out$std_coefficient)), ]
}


write_dsa <- function(dsa, tornado, dir, config) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(dsa, file.path(dir, sprintf("dsa_results_%s.csv", config)),
                   row.names = FALSE)
  utils::write.csv(tornado, file.path(dir, sprintf("dsa_tornado_%s.csv", config)),
                   row.names = FALSE)
  invisible(dir)
}
