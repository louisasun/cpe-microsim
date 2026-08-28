# =============================================================================
# CPE microsimulation: model parameters and hospital configurations
# =============================================================================
#
# Fixed model parameters, strain distributions, the hospital configuration grid,
# and the constructors used by every other file in this package.
#
# Parameter sources are given against each value. Transmission parameters are
# derived from whole-genome-sequencing-confirmed transmission pairs in a
# two-site study of carbapenemase-producing Enterobacterales.
#
# All categorical patient attributes are held as integer codes rather than
# character strings. The codes and their labels are defined below and are used
# consistently by the simulation engine, the detection layer and the output
# writers.
# =============================================================================


# -----------------------------------------------------------------------------
# Integer codes for patient attributes
# -----------------------------------------------------------------------------

# Colonisation state
STATE_S <- 1L   # susceptible
STATE_C <- 2L   # colonised
STATE_I <- 3L   # clinically infected
STATE_LABELS <- c("S", "C", "I")

# Case type
TYPE_SUSCEPTIBLE <- 0L   # never CPE positive during the episode
TYPE_CO          <- 1L   # community-onset: CPE positive on admission
TYPE_HO          <- 2L   # hospital-onset: acquired during the episode
TYPE_READM_C     <- 3L   # readmitted while still colonised
TYPE_LABELS <- c("Susceptible", "CO", "HO", "Readm_C")  # indexed by code + 1

# Transmission route
ROUTE_NONE    <- 0L
ROUTE_CLONAL  <- 1L
ROUTE_PLASMID <- 2L
ROUTE_LABELS <- c(NA_character_, "Clonal", "Plasmid")   # indexed by code + 1

# Episode outcome
OUTCOME_DEAD        <- 1L
OUTCOME_DISCHARGED  <- 2L
OUTCOME_IN_HOSPITAL <- 3L
OUTCOME_LABELS <- c("Dead", "Discharged", "In_Hospital")

# Clone risk
CLONE_HIGH_RISK <- 1L
CLONE_OTHER     <- 2L
CLONE_LABELS <- c("High-risk", "Other")


# -----------------------------------------------------------------------------
# Fixed model parameters
# -----------------------------------------------------------------------------

MODEL_PARAMS <- list(

  # Hospital structure
  n_beds           = 1300,
  n_wards          = 44,
  occupancy_target = 0.85,

  # Simulation horizon, days
  sim_duration = 1095,

  # Admission
  p_co       = 0.0005,   # probability an admission is CPE positive on arrival
  p_readmit  = 0.10,     # probability an admission is drawn from the readmission pool

  # Transmission
  beta_direct  = 0.0008, # per susceptible, per colonised patient, per day, same ward.
                         # Set by calibration; the value here is a placeholder.
  beta_ratio   = 32.0,   # same-ward transmission efficiency relative to different-ward

  p_clonal_direct   = 0.611,  # P(clonal | same ward), 22 of 36 sequenced pairs
  p_clonal_indirect = 0.560,  # P(clonal | different ward), 28 of 50 sequenced pairs
  p_species_jump    = 0.681,  # P(species differs | plasmid transfer), 162 of 238

  # Progression from colonisation to clinical infection, per day
  p_c_to_i = 0.0025,

  # Length of stay, geometric distribution means, days
  los_s_mean = 5.0,
  los_c_mean = 23.0,
  los_i_mean = 48.0,

  # Daily probability of death, by state
  mort_s = 0.009,
  mort_c = 0.009,
  mort_i = 0.015
)


# -----------------------------------------------------------------------------
# CPE-attributable mortality fraction
# -----------------------------------------------------------------------------
#
# The share of deaths in the infected state that is caused by CPE is the excess
# hazard over the baseline hazard. The comparator is the susceptible-state
# hazard, not the colonised-state hazard, because preventing an acquisition
# returns the patient to the susceptible state.
#
# The colonised and susceptible hazards are equal, so a death in the colonised
# state carries no excess hazard and averting that acquisition averts no death.
# Only deaths in the infected state contribute.
#
# Derived from the mortality parameters rather than fixed, so that it tracks any
# change to them and so that it is resampled correctly in probabilistic analysis.

attributable_fraction <- function(mort_i, mort_s) {
  max(0, (mort_i - mort_s) / mort_i)
}

ATTRIBUTABLE_FRACTION <- attributable_fraction(
  MODEL_PARAMS$mort_i, MODEL_PARAMS$mort_s
)


# -----------------------------------------------------------------------------
# Strain distributions
# -----------------------------------------------------------------------------
#
# Species, high-risk clone probability by species, and carbapenemase gene
# frequencies. The contemporary distribution is used for all analyses reported
# here. The historical distribution is retained for the calibration face-validity
# check against the period from which the transmission parameters were derived.

SPECIES_LABELS <- c("K.pn", "E.coli", "Enterobacter", "Other")
CARBA_LABELS   <- c("OXA-48", "NDM", "KPC", "Other")

STRAIN_CONTEMPORARY <- list(
  species_probs    = c(0.45, 0.31, 0.13, 0.11),
  clone_risk_probs = c(0.20, 0.17, 0.18, 0.10),
  carba_probs      = c(0.55, 0.24, 0.20, 0.01)
)

STRAIN_HISTORICAL <- list(
  species_probs    = c(0.44, 0.31, 0.16, 0.09),
  clone_risk_probs = c(0.20, 0.17, 0.18, 0.10),
  carba_probs      = c(0.10, 0.41, 0.43, 0.06)
)


# -----------------------------------------------------------------------------
# Hospital configurations
# -----------------------------------------------------------------------------
#
# census      target daily occupied-bed census is derived from n_beds x occupancy
# n_wards     number of wards, at approximately 30 beds per ward
# ho_target   hospital-onset CPE incidence target, per 10,000 patient-days
# beta        transmission parameter calibrated to reproduce ho_target
# elasticity  d log(incidence) / d log(beta) at the calibrated point, estimated
#             from the calibrated values across incidence targets within each
#             census. Used to seed the per-draw recalibration search.
#
# The calibrated beta values were obtained by matching mean realised hospital-onset
# incidence to the target over 50 replicate three-year simulations, to within 3%.

CONFIG_LOOKUP <- data.frame(
  label = c(
    "C300_HO3",   "C300_HO5",   "C300_HO8",   "C300_HO10",  "C300_HO12",  "C300_HO15",
    "C700_HO3",   "C700_HO5",   "C700_HO8",   "C700_HO10",  "C700_HO12",  "C700_HO15",
    "C1300_HO3",  "C1300_HO5",  "C1300_HO8",  "C1300_HO10", "C1300_HO12", "C1300_HO15",
    "C1700_HO3",  "C1700_HO5",  "C1700_HO8",  "C1700_HO10", "C1700_HO12", "C1700_HO15",
    "C2000_HO3",  "C2000_HO5",  "C2000_HO8",  "C2000_HO10", "C2000_HO12", "C2000_HO15"
  ),
  census = rep(c(300, 700, 1300, 1700, 2000), each = 6),
  n_wards = rep(c(10L, 24L, 44L, 57L, 67L), each = 6),
  ho_target = rep(c(3, 5, 8, 10, 12, 15), times = 5),
  beta = c(
    0.0012507500000000001, 0.0014069687500000002, 0.0015094873046875002,
    0.00154366015625,      0.0015631875000000001, 0.001641296875,
    0.0009627216796875002, 0.0010750039062500001, 0.0011531132812500002,
    0.00119216796875,      0.0012116953125,       0.0012556318359375,
    0.00068445703125,      0.00076256640625,      0.0008260302734375,
    0.0008602031250000001, 0.0008797304687500001, 0.0008992578125000001,
    0.0005770566406250001, 0.00064540234375,      0.0006991025390625,
    0.00072351171875,      0.0007381572265625,    0.0007576845703124999,
    0.000518474609375,     0.0005770566406250001, 0.00062343408203125,
    0.00064296142578125,   0.0006600478515625,    0.0006746933593749999
  ),
  stringsAsFactors = FALSE
)

# Local elasticity of incidence with respect to beta, by census. Estimated as
# log(15 / 3) divided by log(beta at HO 15 / beta at HO 3) within each census.
# Incidence responds steeply to beta: a five-fold change in incidence follows
# from a change in beta of about a third.
CONFIG_ELASTICITY <- local({
  e <- tapply(seq_len(nrow(CONFIG_LOOKUP)), CONFIG_LOOKUP$census, function(idx) {
    d <- CONFIG_LOOKUP[idx, ]
    lo <- d[which.min(d$ho_target), ]
    hi <- d[which.max(d$ho_target), ]
    log(hi$ho_target / lo$ho_target) / log(hi$beta / lo$beta)
  })
  setNames(as.numeric(e), names(e))
})

get_config <- function(label) {
  idx <- which(CONFIG_LOOKUP$label == label)
  if (length(idx) != 1L) {
    stop("Unknown configuration label: ", label,
         "\nAvailable: ", paste(CONFIG_LOOKUP$label, collapse = ", "))
  }
  cfg <- as.list(CONFIG_LOOKUP[idx, ])
  cfg$elasticity <- unname(CONFIG_ELASTICITY[as.character(cfg$census)])
  cfg
}

list_configs <- function() CONFIG_LOOKUP$label


# -----------------------------------------------------------------------------
# Parameter set constructor
# -----------------------------------------------------------------------------

build_params <- function(census, n_wards, beta_direct,
                         p_co = MODEL_PARAMS$p_co,
                         sim_duration = MODEL_PARAMS$sim_duration,
                         strain = c("contemporary", "historical")) {

  strain <- match.arg(strain)
  strain_dist <- if (strain == "historical") STRAIN_HISTORICAL else STRAIN_CONTEMPORARY

  params <- list(
    n_beds           = census,
    n_wards          = as.integer(n_wards),
    occupancy_target = MODEL_PARAMS$occupancy_target,
    sim_duration     = as.integer(sim_duration),

    beta_direct = beta_direct,
    beta_ratio  = MODEL_PARAMS$beta_ratio,

    p_co      = p_co,
    p_readmit = MODEL_PARAMS$p_readmit,
    p_c_to_i  = MODEL_PARAMS$p_c_to_i,

    los_s_mean = MODEL_PARAMS$los_s_mean,
    los_c_mean = MODEL_PARAMS$los_c_mean,
    los_i_mean = MODEL_PARAMS$los_i_mean,

    mort_s = MODEL_PARAMS$mort_s,
    mort_c = MODEL_PARAMS$mort_c,
    mort_i = MODEL_PARAMS$mort_i,

    p_clonal_direct   = MODEL_PARAMS$p_clonal_direct,
    p_clonal_indirect = MODEL_PARAMS$p_clonal_indirect,
    p_species_jump    = MODEL_PARAMS$p_species_jump,

    species_probs    = strain_dist$species_probs,
    clone_risk_probs = strain_dist$clone_risk_probs,
    carba_probs      = strain_dist$carba_probs,

    strain = strain
  )

  params$target_census <- floor(params$n_beds * params$occupancy_target)
  params$beds_per_ward <- floor(params$n_beds / params$n_wards)

  params
}

#' Parameter set for a named configuration, at its calibrated beta.
build_config_params <- function(label, beta = NULL, ...) {
  cfg <- get_config(label)
  build_params(
    census = cfg$census,
    n_wards = cfg$n_wards,
    beta_direct = if (is.null(beta)) cfg$beta else beta,
    ...
  )
}
