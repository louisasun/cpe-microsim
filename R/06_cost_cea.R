# =============================================================================
# CPE microsimulation: costs and cost-effectiveness
# =============================================================================
#
# COST STREAMS
#
# Four streams differ between detection methods, and one does not.
#
#   Testing        every CPE case incurs a swab and contact tracing. The
#                  WGS arm additionally incurs a sequencing cost per isolate.
#                  Both arms are charged the same case count.
#   Investigation  a cluster under investigation consumes infection prevention
#                  staff time for as long as it stays open, whether or not it is
#                  a real transmission cluster. Charged per cluster-week.
#   Surge          triggered where cases concentrate on one ward.
#   Point prevalence survey  triggered where a cluster runs on beyond 60 days.
#   Prevention     acquisitions averted are credited at the treatment and
#                  contact-precaution costs they avoid: a clinical infection at
#                  the infection cost, a colonisation at the colonisation cost,
#                  and every averted acquisition at the contact-tracing cost.
#
# Net cost is the sum of the cost streams minus the prevention credit. Sequencing
# is the only stream unique to the WGS arm, and the increment it produces is
# identical against both comparators because both are charged the same case count.
#
# EFFECT
#
# Two effect measures are reported and they answer different questions.
#
#   Acquisitions averted   what infection prevention acts on. Reported in full,
#                          with no monetary value attached to it.
#   Life years gained      the denominator on which value is judged, because it
#                          can be set alongside published monetary values for
#                          health gain and alongside evaluations of other
#                          interventions.
#
# Life years follow from deaths averted. Only deaths in the infected state have a
# hazard attributable to CPE, and each death averted returns the remaining life
# expectancy, discounted as an annuity.
#
# DISCOUNTING
#
# Costs accrue evenly across the three-year horizon and are discounted at the
# annual rate using the mean annuity factor over that horizon. Life years are
# discounted at the same rate over the remaining life expectancy.
#
# DECISION RULES
#
# Two rules are reported for every comparison, because they can disagree and the
# disagreement bears on how confident an adoption decision can be.
#
#   Ratio test   expected cost per life year gained against a reference value.
#                Because WGS is more costly and on average more effective in
#                every cell, this value is an incremental cost-effectiveness
#                ratio and is also the value at which expected net monetary
#                benefit changes sign.
#   Proportion   net monetary benefit computed within each draw, and the share of
#                draws in which it is positive, with 50% taken as the point at
#                which the draws favour WGS. This uses the whole distribution
#                rather than its mean,
#                so where the cost distribution is right-skewed the two rules can
#                point in different directions.
#
# The values in CEA_SETTINGS are illustrative reference values against which the
# ratio is read. They are not an approved decision threshold, so a result above
# or below SGD 75,000 locates the ratio; the adoption decision remains a policy
# judgement.
#
# The model estimates life years gained through deaths averted and does not model
# post-discharge quality of life, so quality-adjusted life years were not
# estimated. The published monetary values these reference points are drawn from
# are QALY-based, and they are therefore contextual anchors rather than values
# transferable to a life year gained.
# =============================================================================


# -----------------------------------------------------------------------------
# Cost parameters
# -----------------------------------------------------------------------------
# Log-normal, parameterised so the distribution mean is the stated unit cost and
# the coefficient of variation reflects the strength of the underlying estimate.
# Costs are in Singapore dollars.

lognormal_params <- function(mean_val, cv) {
  s2 <- log(1 + cv^2)
  list(mu = log(mean_val) - s2 / 2, sigma = sqrt(s2))
}

COST_DISTRIBUTIONS <- list(
  C_INF      = lognormal_params(9913, 0.25),  # treating one clinical CPE infection
  C_COL      = lognormal_params(1306, 0.25),  # contact precautions for one colonisation
  C_CT       = lognormal_params( 360, 0.20),  # contact tracing for one case
  C_SWAB     = lognormal_params(  60, 0.15),  # one screening swab
  C_WGS      = lognormal_params( 200, 0.30),  # sequencing one isolate
  C_IPC_WEEK = lognormal_params(1620, 0.25),  # investigating one cluster for a week
  C_SURGE    = lognormal_params(1800, 0.20),  # one surge response
  C_PPS      = lognormal_params(1800, 0.20)   # one point-prevalence survey
)

COST_PARAMETER_NAMES <- names(COST_DISTRIBUTIONS)

#' Cost parameters for one draw.
sample_costs <- function(seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  lapply(COST_DISTRIBUTIONS, function(d) rlnorm(1, d$mu, d$sigma))
}

#' Cost parameters at their means, for a deterministic run.
mean_costs <- function() {
  lapply(COST_DISTRIBUTIONS, function(d) exp(d$mu + d$sigma^2 / 2))
}


# -----------------------------------------------------------------------------
# Economic settings
# -----------------------------------------------------------------------------

CEA_SETTINGS <- list(
  horizon_years   = 3,
  discount_rate   = 0.03,
  discount_rate_sensitivity = 0.035,
  remaining_le    = c(5, 8, 12),
  base_le         = 8,
  thresholds      = c(15000, 45000, 75000, 105000),
  adoption_share  = 0.50,
  base_wgs_price  = 200
)

#' Present value of one unit accruing evenly across the horizon.
horizon_discount_factor <- function(horizon, rate) {
  if (rate == 0) return(1)
  ((1 - (1 + rate)^(-horizon)) / rate) / horizon
}

#' Discounted life years returned by one death averted.
discounted_life_years <- function(remaining_le, rate) {
  if (rate == 0) return(remaining_le)
  (1 - (1 + rate)^(-remaining_le)) / rate
}


# -----------------------------------------------------------------------------
# Net cost of one arm, per draw
# -----------------------------------------------------------------------------

weeks <- function(days) ifelse(!is.na(days) & days > 0, days / 7, 0)

REQUIRED_COST_COLUMNS <- c(
  "preventable_ho_total", "preventable_infections", "preventable_deaths_attributable",
  "n_pseudo", "n_merged", "n_correctly_linked", "n_incorrectly_linked",
  "correctly_linked_duration_mean", "pseudo_duration_mean", "merged_duration_mean",
  "incorrectly_linked_duration_mean", "n_surges", "n_prolonged"
)

net_cost <- function(d, costs, n_tested, is_wgs) {

  missing <- setdiff(REQUIRED_COST_COLUMNS, names(d))
  if (length(missing) > 0L) {
    stop("Detection data is missing required column(s): ",
         paste(missing, collapse = ", "),
         "\nNo default is supplied for a missing cost input, because substituting ",
         "one would let the run complete and return a cost that is wrong.")
  }

  testing <- n_tested * (costs$C_SWAB + costs$C_CT + if (is_wgs) costs$C_WGS else 0)

  investigation <- (
    d$n_pseudo             * weeks(d$pseudo_duration_mean) +
    d$n_incorrectly_linked * weeks(d$incorrectly_linked_duration_mean) +
    d$n_merged             * weeks(d$merged_duration_mean) +
    d$n_correctly_linked   * weeks(d$correctly_linked_duration_mean)
  ) * costs$C_IPC_WEEK

  prevention <- d$preventable_infections * costs$C_INF +
                pmax(d$preventable_ho_total - d$preventable_infections, 0) * costs$C_COL +
                d$preventable_ho_total * costs$C_CT

  testing + investigation +
    d$n_surges * costs$C_SURGE +
    d$n_prolonged * costs$C_PPS -
    prevention
}


# -----------------------------------------------------------------------------
# Cost-effectiveness analysis
# -----------------------------------------------------------------------------

#' @param detection    per-draw detection metrics: one row per draw, turnaround
#'                     time and method
#' @param case_counts  per-draw case counts, including n_tested
#' @param config       configuration label, recorded on every output row
#' @param comparator   the arm WGS is compared against. Strategy 1 is the rule
#'                     hospitals run and is the primary comparator; Strategy 2 is
#'                     a liberal rule reported as a sensitivity analysis.
#' @param settings     CEA_SETTINGS, or a modified copy
#' @param cost_seed_base  cost draws are seeded from this base plus the draw
#'                     index, so a rerun reproduces them
#' @param cost_mode  "sampled" draws the eight cost parameters afresh for every
#'   draw, which is what a probabilistic analysis needs. "mean" holds them at
#'   their expected values, which is what a fixed-parameter run needs: sampling
#'   costs over iterations that share one parameter set would present stochastic
#'   spread as though it were economic uncertainty.
run_cea <- function(detection, case_counts, config,
                    comparator = "strategy1",
                    settings = CEA_SETTINGS,
                    cost_mode = c("sampled", "mean"),
                    cost_seed_base = 0L) {

  cost_mode <- match.arg(cost_mode)

  iters <- sort(unique(detection$iteration))
  tats  <- sort(unique(detection$wgs_tat))
  n <- length(iters)
  if (n == 0L) stop("No draws found in the detection data.")

  cc <- case_counts[match(iters, case_counts$iteration), ]
  if (anyNA(cc$iteration)) stop("Case counts are missing for one or more draws.")
  n_tested <- cc$n_co + cc$n_ho

  block <- function(method, tat) {
    b <- detection[detection$method == method & detection$wgs_tat == tat, ]
    b <- b[match(iters, b$iteration), ]
    if (anyNA(b$iteration)) {
      stop("Missing rows for method '", method, "' at turnaround ", tat,
           " in configuration ", config)
    }
    b
  }

  # One cost set per draw, shared across arms and turnaround times so that arms
  # are compared under identical prices within a draw.
  costs <- if (cost_mode == "mean") {
    m <- mean_costs()
    rep(list(m), n)
  } else {
    lapply(iters, function(i) sample_costs(cost_seed_base + i))
  }

  price_matrix <- do.call(rbind, lapply(costs, function(k) unlist(k)))
  colnames(price_matrix) <- COST_PARAMETER_NAMES

  cost_vec <- function(b, is_wgs) {
    vapply(seq_len(n), function(j) {
      net_cost(b[j, ], costs[[j]], n_tested[j], is_wgs)
    }, numeric(1))
  }

  comp <- block(comparator, tats[1])
  comp_cost   <- cost_vec(comp, FALSE)
  comp_acq    <- comp$preventable_ho_total
  comp_deaths <- comp$preventable_deaths_attributable

  # The comparator arms are independent of WGS turnaround time. A difference here
  # means the detection blocks have been mislabelled.
  for (tat in tats[-1]) {
    if (max(abs(block(comparator, tat)$preventable_deaths_attributable - comp_deaths)) > 1e-9) {
      stop("Comparator '", comparator, "' varies across turnaround blocks in ",
           config, ", which it cannot. Check how the detection table was built.")
    }
  }

  df_cost <- horizon_discount_factor(settings$horizon_years, settings$discount_rate)

  arms <- list()
  for (tat in tats) {
    b <- block("wgs", tat)
    arms[[as.character(tat)]] <- list(
      cost   = cost_vec(b, TRUE),
      acq    = b$preventable_ho_total,
      deaths = b$preventable_deaths_attributable
    )
  }

  # --- Acquisitions averted, undiscounted -----------------------------------
  q <- function(x, p) unname(stats::quantile(x, p))
  acq_rows <- list(data.frame(
    config = config, arm = comparator, wgs_tat = NA_real_,
    acquisitions_averted_mean = mean(comp_acq),
    acquisitions_averted_q025 = q(comp_acq, 0.025),
    acquisitions_averted_q975 = q(comp_acq, 0.975),
    stringsAsFactors = FALSE
  ))
  for (tat in tats) {
    a <- arms[[as.character(tat)]]$acq
    acq_rows[[length(acq_rows) + 1L]] <- data.frame(
      config = config, arm = "wgs", wgs_tat = tat,
      acquisitions_averted_mean = mean(a),
      acquisitions_averted_q025 = q(a, 0.025),
      acquisitions_averted_q975 = q(a, 0.975),
      stringsAsFactors = FALSE
    )
  }
  acquisitions <- do.call(rbind, acq_rows)

  # --- Cost per life year gained, and net monetary benefit -------------------
  ratio_rows <- list()
  nmb_rows <- list()
  draw_rows <- list()

  rates <- unique(c(settings$discount_rate, settings$discount_rate_sensitivity))

  for (rate in rates) {
    dfc <- horizon_discount_factor(settings$horizon_years, rate)
    for (le in settings$remaining_le) {
      annuity <- discounted_life_years(le, rate)
      for (tat in tats) {
        a <- arms[[as.character(tat)]]

        delta_cost   <- (a$cost - comp_cost) * dfc
        delta_deaths <- a$deaths - comp_deaths
        delta_acq    <- a$acq - comp_acq
        lyg          <- delta_deaths * annuity

        mean_cost <- mean(delta_cost)
        mean_lyg  <- mean(lyg)

        # A ratio is only interpretable where WGS costs more and achieves more.
        # Where it costs less and achieves more it is dominant, and dividing one
        # by the other returns a negative number that reads like a ratio and is
        # not one. Where it achieves less, the comparison has changed direction
        # and the ratio says nothing about it either. In every case but the
        # first the comparison rests on net monetary benefit, which stays
        # interpretable as the incremental effect approaches and crosses zero.
        # The verdict strings below state the direction of each comparison in
        # plain words rather than using the label dominant.
        verdict <- if (mean_lyg > 0 && mean_cost > 0) {
          "costs more, gains more life years"
        } else if (mean_lyg > 0) {
          "costs less and gains more life years"
        } else if (mean_lyg < 0 && mean_cost > 0) {
          "costs more and gains fewer life years"
        } else if (mean_lyg < 0) {
          "costs less, gains fewer life years"
        } else {
          "no difference in life years"
        }
        ratio_meaningful <- verdict == "costs more, gains more life years"

        ratio_rows[[length(ratio_rows) + 1L]] <- data.frame(
          config = config, comparator = comparator, wgs_tat = tat,
          remaining_le = le, discount_rate = rate, n_draws = n,
          delta_cost_mean = mean_cost,
          delta_cost_q025 = q(delta_cost, 0.025),
          delta_cost_q975 = q(delta_cost, 0.975),
          delta_acquisitions_mean = mean(delta_acq),
          delta_deaths_mean = mean(delta_deaths),
          lyg_mean = mean_lyg,
          lyg_q025 = q(lyg, 0.025),
          lyg_q975 = q(lyg, 0.975),
          cost_per_lyg = if (ratio_meaningful) mean_cost / mean_lyg else NA_real_,
          verdict = verdict,
          stringsAsFactors = FALSE
        )

        for (lambda in settings$thresholds) {
          nmb <- lambda * lyg - delta_cost
          nmb_rows[[length(nmb_rows) + 1L]] <- data.frame(
            config = config, comparator = comparator, wgs_tat = tat,
            remaining_le = le, discount_rate = rate, threshold = lambda,
            n_draws = n,
            nmb_mean = mean(nmb),
            nmb_median = stats::median(nmb),
            nmb_q025 = q(nmb, 0.025),
            nmb_q975 = q(nmb, 0.975),
            pct_positive = 100 * mean(nmb > 0),
            supports_adoption = mean(nmb > 0) >= settings$adoption_share,
            stringsAsFactors = FALSE
          )
        }

        if (le == settings$base_le && rate == settings$discount_rate) {
          draw_rows[[length(draw_rows) + 1L]] <- data.frame(
            config = config, comparator = comparator, wgs_tat = tat,
            iteration = iters,
            delta_cost = delta_cost,
            delta_acquisitions = delta_acq,
            delta_deaths = delta_deaths,
            lyg = lyg,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  ratios <- do.call(rbind, ratio_rows)
  nmb <- do.call(rbind, nmb_rows)
  draws <- do.call(rbind, draw_rows)

  # --- Sequencing price at which each threshold is met -----------------------
  # Cost per life year gained is linear in the sequencing price, because the only
  # stream that price enters is a fixed number of isolates. The price at which
  # the ratio reaches a threshold therefore follows in closed form.
  base <- ratios[ratios$remaining_le == settings$base_le &
                 ratios$discount_rate == settings$discount_rate, ]
  df_base <- horizon_discount_factor(settings$horizon_years, settings$discount_rate)

  # The expected sequencing outlay at the base price, and what one dollar of
  # price change moves it by. Both are taken from the draws rather than from the
  # means, because the sampled price and the case count both vary across draws.
  seq_outlay <- mean(n_tested * price_matrix[, "C_WGS"]) * df_base
  per_dollar <- mean(n_tested * price_matrix[, "C_WGS"] / settings$base_wgs_price) *
                df_base

  breakeven_rows <- list()
  for (r in seq_len(nrow(base))) {
    row <- base[r, ]
    cost_ex_seq <- row$delta_cost_mean - seq_outlay
    for (lambda in settings$thresholds) {
      price <- if (row$lyg_mean > 0) {
        (lambda * row$lyg_mean - cost_ex_seq) / per_dollar
      } else NA_real_
      breakeven_rows[[length(breakeven_rows) + 1L]] <- data.frame(
        config = config, comparator = comparator, wgs_tat = row$wgs_tat,
        threshold = lambda, breakeven_wgs_price = price,
        stringsAsFactors = FALSE
      )
    }
  }
  breakeven <- do.call(rbind, breakeven_rows)

  list(
    acquisitions = acquisitions,
    ratios = ratios,
    nmb = nmb,
    draws = draws,
    breakeven = breakeven,
    prices = as.data.frame(price_matrix),
    cost_mode = cost_mode
  )
}


#' Write the analysis outputs to a directory.
write_cea <- function(cea, dir, config) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- function(nm) file.path(dir, sprintf("cea_%s_%s.csv", nm, config))
  utils::write.csv(cea$acquisitions, f("acquisitions_averted"), row.names = FALSE)
  utils::write.csv(cea$ratios,       f("cost_per_lyg"),         row.names = FALSE)
  utils::write.csv(cea$nmb,          f("net_monetary_benefit"), row.names = FALSE)
  utils::write.csv(cea$draws,        f("draws"),                row.names = FALSE)
  utils::write.csv(cea$breakeven,    f("breakeven_price"),      row.names = FALSE)
  invisible(dir)
}
