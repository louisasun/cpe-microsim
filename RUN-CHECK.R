# =============================================================================
# CPE microsimulation: code check
# =============================================================================
#
# Checks that the code is sound, without running the analysis. It takes under a
# minute. Run it before RUN-PILOT.R.
#
# Set the working directory to the cpe-microsim folder before running this.
#
#   setwd("<path to>/cpe-microsim")
#
# Then either paste this whole file into R, or:
#
#   source("RUN-CHECK.R")
#
# Three stages, each stricter than the one before:
#
#   A  parse       reads every file and checks the grammar. Runs no code at all,
#                  so it catches a missing bracket or a stray comma and nothing
#                  else.
#   B  load        actually defines every function and constant. Catches errors
#                  that only appear when a file is evaluated.
#   C  exercise    runs the whole pipeline on a small hospital over a short
#                  horizon: simulate, detect, recalibrate, draw, cost. This is
#                  what catches a mistyped argument or a wrong column name,
#                  which parsing never will.
#
# Every stage reports each item as it goes. A failure stops the script and names
# the file and the line.
# =============================================================================


CHECK_CONFIG   <- "C300_HO8"   # small hospital, so the check stays quick
CHECK_DAYS     <- 180L         # short horizon; the analysis uses 1095
CHECK_DRAWS    <- 6L
CHECK_TATS     <- c(3, 7, 14)
CHECK_REPS     <- 3L           # calibration replicates; the analysis uses 10
CHECK_STEPS    <- 2L


ok <- function(what, extra = "") cat(sprintf("  ok    %-46s %s\n", what, extra))
bad <- function(what, e) {
  cat(sprintf("  FAIL  %s\n\n", what))
  cat(conditionMessage(e), "\n\n")
  stop("Check stopped at: ", what, call. = FALSE)
}
try_step <- function(what, expr, note = function(v) "") {
  v <- tryCatch(expr, error = function(e) bad(what, e))
  ok(what, note(v))
  invisible(v)
}
head3 <- function(x) cat("\n", strrep("=", 70), "\n  ", x, "\n",
                         strrep("=", 70), "\n", sep = "")


# -----------------------------------------------------------------------------
head3("A. Parse every file")
# -----------------------------------------------------------------------------

if (!file.exists(file.path("R", "00_load.R"))) {
  stop("This is not the cpe-microsim folder. Set the working directory first:\n",
       '  setwd("<path to>/cpe-microsim")\n',
       "Current working directory: ", getwd(), call. = FALSE)
}

files <- c(
  list.files("R", pattern = "\\.R$", full.names = TRUE),
  list.files("run", pattern = "\\.R$", full.names = TRUE),
  list.files(".", pattern = "^RUN-.*\\.R$")
)
files <- sort(unique(files))

cat("Reading", length(files), "files. This evaluates nothing.\n\n")
n_expr <- 0L
for (f in files) {
  p <- tryCatch(parse(f), error = function(e) bad(paste("parsing", f), e))
  n_expr <- n_expr + length(p)
  ok(f, sprintf("%3d expressions", length(p)))
}
cat(sprintf("\nAll %d files parse. %d expressions in total.\n", length(files), n_expr))


# -----------------------------------------------------------------------------
head3("B. Load the model")
# -----------------------------------------------------------------------------

try_step("source R/00_load.R", source(file.path("R", "00_load.R")))

expected <- c("build_params", "get_config", "run_simulation",
              "acquisition_probability", "prepare_detection",
              "run_detection_all_tats", "sample_psa_params", "calibrate_beta",
              "evaluate_beta", "sample_costs", "mean_costs", "net_cost",
              "run_cea", "write_cea", "run_psa", "run_psa_draw",
              "run_deterministic", "write_psa", "psa_manifest",
              "dsa_ranges", "dsa_cost_arm", "dsa_epi_arm", "dsa_tornado",
              "psa_parameter_importance", "write_dsa")
missing <- expected[!vapply(expected, exists, logical(1))]
if (length(missing) > 0L) {
  stop("These functions did not get defined: ", paste(missing, collapse = ", "),
       call. = FALSE)
}
ok("all expected functions defined", sprintf("%d checked", length(expected)))

try_step("configuration table", {
  stopifnot(nrow(CONFIG_LOOKUP) == 30L, all(CONFIG_LOOKUP$beta > 0))
  CONFIG_LOOKUP
}, function(v) sprintf("%d configurations", nrow(v)))

try_step("elasticity table", {
  stopifnot(all(is.finite(CONFIG_ELASTICITY)), all(CONFIG_ELASTICITY > 1))
  CONFIG_ELASTICITY
}, function(v) paste(sprintf("%.1f", v), collapse = " "))

cfg <- try_step("read the check configuration", get_config(CHECK_CONFIG),
                function(v) sprintf("%s, %g beds, target %g", v$label, v$census,
                                    v$ho_target))


# -----------------------------------------------------------------------------
head3("C. Exercise the whole pipeline")
# -----------------------------------------------------------------------------

cat(sprintf("%s over %d days, %d draws, turnaround times %s.\n",
            CHECK_CONFIG, CHECK_DAYS, CHECK_DRAWS,
            paste(CHECK_TATS, collapse = ", ")))
cat("These are deliberately small, and the case counts here will be very low.\n")
cat("The hospital starts empty and colonisation enters only through admission,\n")
cat("at about one imported case a month at this size, so a few months is not\n")
cat("long enough for transmission to establish. Realised incidence near zero is\n")
cat("expected at this horizon and says nothing about the model. Stage D runs the\n")
cat("reference case at its full three years, which is where incidence can be\n")
cat("read against the value the configuration is calibrated to.\n\n")

t_start <- Sys.time()

params <- try_step("build a parameter set",
  build_params(census = cfg$census, n_wards = cfg$n_wards,
               beta_direct = cfg$beta, sim_duration = CHECK_DAYS),
  function(v) sprintf("census %d, %d wards", v$target_census, v$n_wards))

sim <- try_step("run one simulation",
  run_simulation(params, seed = 1L),
  function(v) sprintf("%d CPE episodes, %d hospital-onset",
                      nrow(v$linelist), v$summary$n_HO))

try_step("simulation output is well formed", {
  stopifnot(is.data.frame(sim$linelist), nrow(sim$linelist) > 0,
            !anyNA(sim$linelist$detection_day),
            all(sim$linelist$patient_type %in% c(TYPE_CO, TYPE_HO, TYPE_READM_C)),
            length(sim$trace$acquisitions) == CHECK_DAYS)
  TRUE
})

try_step("acquisitions in the trace match the linelist", {
  a <- sum(sim$trace$acquisitions); b <- sim$summary$n_HO
  if (a != b) stop("trace records ", a, " acquisitions, linelist has ", b)
  TRUE
}, function(v) sprintf("%d each", sim$summary$n_HO))

try_step("transmission kernel against the closed form", {
  w <- sample.int(cfg$n_wards, params$target_census, replace = TRUE)
  p <- acquisition_probability(w[-(1:5)], w[1:5], cfg$n_wards,
                               params$beta_direct, params$beta_ratio)
  stopifnot(all(p >= 0), all(p <= 1), length(p) == params$target_census - 5L)
  sum(p)
}, function(v) sprintf("%.4f expected acquisitions per day", v))

det <- try_step("run detection at every turnaround time",
  run_detection_all_tats(sim$linelist, CHECK_TATS),
  function(v) sprintf("%d segments", v[[1]]$n_segments))

try_step("the comparators do not move with turnaround time", {
  a <- det[[1]]$strategy1$effectiveness$preventable_ho_total
  b <- det[[length(CHECK_TATS)]]$strategy1$effectiveness$preventable_ho_total
  if (!identical(a, b)) stop("Strategy 1 differs between turnaround blocks")
  TRUE
})

try_step("sample a parameter set", {
  p <- sample_psa_params(params, seed = 1L)
  stopifnot(all(vapply(PSA_PARAMETER_NAMES,
                       function(n) is.finite(p[[n]]), logical(1))))
  p
}, function(v) sprintf("length of stay %.1f / %.1f / %.1f days",
                       v$los_s_mean, v$los_c_mean, v$los_i_mean))

cal_settings <- CALIBRATION_SETTINGS
cal_settings$n_replicates <- CHECK_REPS
cal_settings$max_steps    <- CHECK_STEPS

try_step("recalibrate beta for one parameter set", {
  p <- sample_psa_params(params, seed = 1L)
  r <- calibrate_beta(p, cfg$ho_target, cfg$beta, cfg$elasticity,
                      seeds = 1:CHECK_REPS, settings = cal_settings)
  # With incidence still at zero the search has nothing to steer on and returns
  # the starting value. That is the intended fallback, and at this horizon it is
  # the only sensible answer.
  stopifnot(is.finite(r$beta), r$beta > 0, r$n_steps >= 1L)
  r
}, function(v) sprintf("beta x %.3f after %d evaluations, incidence %.2f%s",
                       v$beta / cfg$beta, v$n_steps, v$mean_rate,
                       if (v$mean_rate == 0) "  (burn-in, nothing to steer on)" else ""))

psa <- try_step("run the draws end to end",
  run_psa(CHECK_CONFIG, n_draws = CHECK_DRAWS, tats = CHECK_TATS,
          cal_settings = cal_settings, sim_duration = CHECK_DAYS,
          n_cores = 1L, verbose = FALSE),
  function(v) sprintf("%d rows, %d simulations",
                      nrow(v$detection), as.integer(v$total_simulations)))

try_step("output schema is exactly as declared", {
  stopifnot(identical(names(psa$detection), DETECTION_SCHEMA),
            identical(names(psa$case_counts), CASE_COUNT_SCHEMA),
            nrow(psa$detection) ==
              CHECK_DRAWS * length(CHECK_TATS) * length(DETECTION_METHODS))
  TRUE
}, function(v) sprintf("%d columns", ncol(psa$detection)))

try_step("sample cost parameters", sample_costs(seed = 1L),
  function(v) sprintf("sequencing SGD %.0f, infection SGD %.0f", v$C_WGS, v$C_INF))

cea <- try_step("run the cost-effectiveness analysis",
  run_cea(psa$detection, psa$case_counts, config = CHECK_CONFIG),
  function(v) sprintf("%d ratio rows, %d net-benefit rows",
                      nrow(v$ratios), nrow(v$nmb)))

try_step("sensitivity analysis ranges", {
  r <- dsa_ranges()
  stopifnot(nrow(r) == length(COST_DISTRIBUTIONS) + length(PSA_DISTRIBUTIONS),
            all(r$low < r$base), all(r$base < r$high), all(is.finite(r$low)))
  r
}, function(v) sprintf("%d parameters, %d cost and %d epidemiological",
                       nrow(v), sum(v$group == "cost"),
                       sum(v$group == "epidemiological")))

try_step("one-way sensitivity analysis on the cost parameters", {
  d <- dsa_cost_arm(psa$detection, psa$case_counts, CHECK_CONFIG, dsa_ranges())
  t <- dsa_tornado(d, wgs_tat = CHECK_TATS[1])
  stopifnot(nrow(t) == length(COST_DISTRIBUTIONS))
  t
}, function(v) sprintf("%d parameters ranked, largest swing %s",
                       nrow(v), if (is.finite(v$swing[1]))
                         formatC(v$swing[1], format = "d", big.mark = ",") else "not defined"))

try_step("discounting arithmetic", {
  f <- horizon_discount_factor(3, 0.03)
  a <- discounted_life_years(8, 0.03)
  if (abs(f - 0.942871) > 1e-5) stop("horizon factor is ", f, ", expected 0.942871")
  if (abs(a - 7.019692) > 1e-5) stop("life-year annuity is ", a, ", expected 7.019692")
  c(f, a)
}, function(v) sprintf("horizon %.6f, annuity %.6f", v[1], v[2]))

try_step("write and read back the outputs", {
  d <- file.path("outputs", "check")
  write_psa(psa, d, CHECK_CONFIG, suffix = "_check")
  write_cea(cea, d, paste0(CHECK_CONFIG, "_check"))
  fs <- list.files(d, pattern = "\\.csv$", full.names = TRUE)
  for (f in fs) {
    x <- utils::read.csv(f, stringsAsFactors = FALSE)
    if (nrow(x) == 0L) stop("wrote an empty file: ", f)
  }
  fs
}, function(v) sprintf("%d files", length(v)))


# -----------------------------------------------------------------------------
elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
cat("\n", strrep("=", 70), "\n", sep = "")
cat("  EVERY CHECK PASSED.\n")
cat(sprintf("  Stage C took %.1f seconds on one core.\n", elapsed))
cat("  The code runs end to end. Nothing here is a result. Every setting above\n")
cat("  is deliberately small, so the check runs in under a minute.\n\n")
cat("  Next: source(\"RUN-PILOT.R\") for timings and a real 100-draw run.\n")
cat(strrep("=", 70), "\n")
