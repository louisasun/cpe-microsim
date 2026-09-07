# =============================================================================
# CPE microsimulation: probabilistic sensitivity analysis parameters
# =============================================================================
#
# Twelve epidemiological parameters are sampled jointly on each draw. Beta
# distributions are used for probabilities and gamma distributions for length of
# stay, each parameterised so that its mean is the base-case value and its spread
# reflects the evidence the value rests on.
#
# Where a parameter is estimated from a count, the beta shape parameters are the
# counts themselves, so the precision of the underlying observation passes
# directly into the distribution. The transmission-route parameters are of this
# kind: they come from sequenced transmission pairs, and their shape parameters
# are the numbers of pairs.
#
# The transmission parameter beta is excluded from this list and is recalibrated
# within each draw, because the parameters sampled here change transmission, and
# holding beta at its base-case value would let realised incidence drift away
# from the incidence the configuration is defined by. See 05_calibration.R.
# =============================================================================


PSA_DISTRIBUTIONS <- list(

  # Admission
  p_co      = list(type = "beta", mean = 0.0005, shape1 = 8.0,   shape2 = 15992.0),
  p_readmit = list(type = "beta", mean = 0.10,   shape1 = 36.0,  shape2 = 324.0),

  # Progression from colonisation to clinical infection
  p_c_to_i  = list(type = "beta", mean = 0.0025, shape1 = 12.5,  shape2 = 4988.0),

  # Length of stay, days
  los_s_mean = list(type = "gamma", mean = 5.0,  shape = 25.0, rate = 5.00),
  los_c_mean = list(type = "gamma", mean = 23.0, shape = 84.6, rate = 3.68),
  los_i_mean = list(type = "gamma", mean = 48.0, shape = 36.5, rate = 0.76),

  # Daily probability of death, by state
  mort_s = list(type = "beta", mean = 0.009, shape1 = 46.4, shape2 = 5110.0),
  mort_c = list(type = "beta", mean = 0.009, shape1 = 22.4, shape2 = 2466.0),
  mort_i = list(type = "beta", mean = 0.015, shape1 = 23.9, shape2 = 1570.0),

  # Transmission route, from sequenced transmission pairs
  p_clonal_direct   = list(type = "beta", mean = 0.611, shape1 = 22.0,  shape2 = 14.0),
  p_clonal_indirect = list(type = "beta", mean = 0.560, shape1 = 28.0,  shape2 = 22.0),
  p_species_jump    = list(type = "beta", mean = 0.681, shape1 = 162.0, shape2 = 76.0)
)

PSA_PARAMETER_NAMES <- names(PSA_DISTRIBUTIONS)


#' Draw one parameter set.
#'
#' @param base_params a parameter list from build_params()
#' @param seed        seed for this draw's parameter sampling. Sampling uses its
#'                    own RNG state so that the parameter values for a given draw
#'                    do not depend on how many simulations preceded it.
sample_psa_params <- function(base_params, seed = NULL) {

  if (!is.null(seed)) set.seed(seed)

  p <- base_params
  for (nm in PSA_PARAMETER_NAMES) {
    d <- PSA_DISTRIBUTIONS[[nm]]
    p[[nm]] <- switch(d$type,
      beta  = rbeta(1, d$shape1, d$shape2),
      gamma = rgamma(1, shape = d$shape, rate = d$rate),
      stop("Unknown distribution type: ", d$type)
    )
  }

  p$target_census <- floor(p$n_beds * p$occupancy_target)
  p$beds_per_ward <- floor(p$n_beds / p$n_wards)
  p
}


#' The sampled values of one parameter set, as a one-row data frame.
psa_params_row <- function(p) {
  as.data.frame(p[PSA_PARAMETER_NAMES], stringsAsFactors = FALSE)
}
