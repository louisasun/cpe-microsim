# =============================================================================
# CPE microsimulation: transmission simulation engine
# =============================================================================
#
# Stochastic individual-based simulation of admission, transmission, progression,
# mortality and discharge in an acute hospital, over a daily timestep.
#
# Each day, in this order:
#   1. transmission   susceptible patients acquire CPE from colonised patients
#   2. progression    colonised patients progress to clinical infection
#   3. mortality      patients die, at a state-specific daily hazard
#   4. discharge      patients reaching their expected discharge day leave
#   5. admission      free beds are filled, from the readmission pool or anew
#
# Occupancy is held at a fixed target census. Beds freed by death or discharge on
# a given day are refilled the same day, so the inpatient population is a fixed
# set of slots. Patient attributes are held as parallel atomic vectors indexed by
# slot, and each daily step is applied to all patients at once.
#
# Transmission is a Bernoulli trial per susceptible-colonised pair per day, at
# beta_direct within a ward and beta_direct / beta_ratio between wards. A
# susceptible patient therefore escapes acquisition on a given day with
# probability (1 - beta_direct)^k * (1 - beta_indirect)^m, where k is the number
# of colonised patients on their ward and m the number elsewhere. Where a patient
# does acquire CPE, the source is the first colonised patient whose trial
# succeeds, sampled from that conditional distribution.
#
# Patients in the infected state do not transmit; all onward transmission comes
# from the colonised state.
#
# The output is a linelist of every CPE-positive episode that records the true
# transmission chain: the source patient and episode for each acquisition, and
# whether the acquisition was clonal or plasmid-mediated. Detection analysis is
# applied to this linelist afterwards and does not feed back into transmission.
# =============================================================================


# -----------------------------------------------------------------------------
# Growable column store
# -----------------------------------------------------------------------------
# Records are appended in blocks. Capacity doubles when exhausted, so appending
# n records costs O(n) overall.

new_store <- function(fields, capacity = 4096L) {
  s <- new.env(parent = emptyenv())
  s$n <- 0L
  s$capacity <- capacity
  s$fields <- fields
  for (f in fields) assign(f, rep(NA_integer_, capacity), envir = s)
  s
}

store_grow <- function(s, needed) {
  if (s$n + needed <= s$capacity) return(invisible(NULL))
  new_cap <- s$capacity
  while (s$n + needed > new_cap) new_cap <- new_cap * 2L
  pad <- rep(NA_integer_, new_cap - s$capacity)
  for (f in s$fields) assign(f, c(get(f, envir = s), pad), envir = s)
  s$capacity <- new_cap
  invisible(NULL)
}

store_append <- function(s, values) {
  k <- length(values[[1L]])
  if (k == 0L) return(invisible(NULL))
  store_grow(s, k)
  at <- (s$n + 1L):(s$n + k)
  for (f in s$fields) {
    v <- get(f, envir = s)
    v[at] <- values[[f]]
    assign(f, v, envir = s)
  }
  s$n <- s$n + k
  invisible(NULL)
}

store_take <- function(s) {
  if (s$n == 0L) {
    out <- lapply(s$fields, function(f) get(f, envir = s)[0L])
  } else {
    out <- lapply(s$fields, function(f) get(f, envir = s)[seq_len(s$n)])
  }
  names(out) <- s$fields
  out
}


# -----------------------------------------------------------------------------
# Length of stay
# -----------------------------------------------------------------------------
# Geometric with the stated mean, so a stay of at least one day.

draw_los <- function(n, mean_los) {
  if (n == 0L) return(integer(0))
  as.integer(rgeom(n, prob = 1 / mean_los)) + 1L
}


# -----------------------------------------------------------------------------
# Strain assignment
# -----------------------------------------------------------------------------

assign_strain <- function(n, params) {
  if (n == 0L) {
    return(list(species = integer(0), clone_risk = integer(0), carba = integer(0)))
  }
  species <- sample.int(4L, n, replace = TRUE, prob = params$species_probs)
  clone_risk <- ifelse(runif(n) < params$clone_risk_probs[species],
                       CLONE_HIGH_RISK, CLONE_OTHER)
  carba <- sample.int(4L, n, replace = TRUE, prob = params$carba_probs)
  list(species = species, clone_risk = as.integer(clone_risk), carba = carba)
}

# Plasmid-mediated acquisition. The carbapenemase gene is carried on the plasmid
# and is therefore always retained. The species may change, because the plasmid
# can transfer into a different host. Clone risk is drawn afresh, because the
# recipient is a different bacterial lineage.
inherit_plasmid <- function(donor_species, donor_carba, params) {
  species <- donor_species
  if (runif(1) < params$p_species_jump) {
    others <- setdiff(1:4, donor_species)
    p <- params$species_probs[others]
    species <- others[sample.int(length(others), 1L, prob = p / sum(p))]
  }
  clone_risk <- if (runif(1) < params$clone_risk_probs[species]) {
    CLONE_HIGH_RISK
  } else {
    CLONE_OTHER
  }
  list(species = species, clone_risk = clone_risk, carba = donor_carba)
}


# -----------------------------------------------------------------------------
# Daily acquisition probability
# -----------------------------------------------------------------------------
#
# Transmission is a Bernoulli trial per susceptible-colonised pair per day, at
# beta_direct within a ward and beta_direct / beta_ratio between wards. A
# susceptible patient escapes acquisition on a given day only by escaping every
# one of those trials, so
#
#   P(acquire) = 1 - (1 - beta_direct)^k * (1 - beta_indirect)^m
#
# with k colonised patients on the patient's own ward and m elsewhere. Only the
# counts enter, not the identity of the colonised patients, so the probability is
# computed for every susceptible patient at once.
#
# This is the model's central assumption and it is exposed separately so that it
# can be checked against the pairwise trials it stands for.
#
# @param sus_ward  ward of each susceptible patient
# @param col_ward  ward of each colonised patient
acquisition_probability <- function(sus_ward, col_ward, n_wards,
                                    beta_direct, beta_ratio) {
  n_col <- length(col_ward)
  if (n_col == 0L || length(sus_ward) == 0L) return(numeric(length(sus_ward)))
  beta_indirect <- beta_direct / beta_ratio
  n_same <- tabulate(col_ward, nbins = n_wards)[sus_ward]
  n_diff <- n_col - n_same
  1 - exp(n_same * log1p(-beta_direct) + n_diff * log1p(-beta_indirect))
}


# -----------------------------------------------------------------------------
# Simulation
# -----------------------------------------------------------------------------

run_simulation <- function(params, seed = NULL, verbose = FALSE) {

  if (!is.null(seed) && !is.na(seed) && seed > 0) set.seed(seed)

  N        <- as.integer(params$target_census)
  n_wards  <- as.integer(params$n_wards)
  duration <- as.integer(params$sim_duration)

  bd <- params$beta_direct
  bi <- params$beta_direct / params$beta_ratio

  mort_by_state <- c(params$mort_s, params$mort_c, params$mort_i)
  los_by_state  <- c(params$los_s_mean, params$los_c_mean, params$los_i_mean)

  # --- inpatient slots -------------------------------------------------------
  occupied   <- logical(N)
  patient_id <- integer(N); episode_id <- integer(N)
  adm_day    <- integer(N); det_day    <- integer(N)
  exp_disch  <- integer(N); ward       <- integer(N)
  state      <- integer(N); ptype      <- integer(N)
  species    <- integer(N); clone_risk <- integer(N); carba <- integer(N)
  route      <- integer(N)
  src_pid    <- integer(N); src_eid    <- integer(N)

  # --- readmission pool ------------------------------------------------------
  # Every discharged patient joins the pool and may be readmitted later.
  pool_cap <- 8192L
  rp_pid <- integer(pool_cap); rp_eid <- integer(pool_cap)
  rp_state <- integer(pool_cap); rp_species <- integer(pool_cap)
  rp_clone <- integer(pool_cap); rp_carba <- integer(pool_cap)
  rp_n <- 0L

  pool_add <- function(idx) {
    k <- length(idx)
    if (k == 0L) return(invisible(NULL))
    if (rp_n + k > pool_cap) {
      new_cap <- pool_cap
      while (rp_n + k > new_cap) new_cap <- new_cap * 2L
      pad <- new_cap - pool_cap
      rp_pid     <<- c(rp_pid,     integer(pad))
      rp_eid     <<- c(rp_eid,     integer(pad))
      rp_state   <<- c(rp_state,   integer(pad))
      rp_species <<- c(rp_species, integer(pad))
      rp_clone   <<- c(rp_clone,   integer(pad))
      rp_carba   <<- c(rp_carba,   integer(pad))
      pool_cap   <<- new_cap
    }
    at <- (rp_n + 1L):(rp_n + k)
    rp_pid[at]     <<- patient_id[idx]
    rp_eid[at]     <<- episode_id[idx]
    rp_state[at]   <<- state[idx]
    rp_species[at] <<- species[idx]
    rp_clone[at]   <<- clone_risk[idx]
    rp_carba[at]   <<- carba[idx]
    rp_n <<- rp_n + k
    invisible(NULL)
  }

  # Removal moves the last pool entry into the vacated position. The pool is
  # sampled uniformly, so its order does not affect the result.
  pool_remove <- function(pos) {
    for (p in sort(pos, decreasing = TRUE)) {
      if (p < rp_n) {
        rp_pid[p]     <<- rp_pid[rp_n]
        rp_eid[p]     <<- rp_eid[rp_n]
        rp_state[p]   <<- rp_state[rp_n]
        rp_species[p] <<- rp_species[rp_n]
        rp_clone[p]   <<- rp_clone[rp_n]
        rp_carba[p]   <<- rp_carba[rp_n]
      }
      rp_n <<- rp_n - 1L
    }
    invisible(NULL)
  }

  # --- linelist --------------------------------------------------------------
  ll_fields <- c("patient_id", "episode_id", "admission_day", "detection_day",
                 "discharge_day", "ward", "species", "clone_risk", "carbapenemase",
                 "patient_type", "transmission_type", "source_patient_id",
                 "source_episode_id", "final_state", "outcome")
  ll <- new_store(ll_fields, capacity = 4096L)

  record_episodes <- function(idx, day, outcome) {
    if (length(idx) == 0L) return(invisible(NULL))
    keep <- idx[state[idx] != STATE_S | ptype[idx] != TYPE_SUSCEPTIBLE]
    if (length(keep) == 0L) return(invisible(NULL))
    store_append(ll, list(
      patient_id        = patient_id[keep],
      episode_id        = episode_id[keep],
      admission_day     = adm_day[keep],
      detection_day     = det_day[keep],
      discharge_day     = if (outcome == OUTCOME_IN_HOSPITAL) {
                            rep(NA_integer_, length(keep))
                          } else {
                            rep(as.integer(day), length(keep))
                          },
      ward              = ward[keep],
      species           = species[keep],
      clone_risk        = clone_risk[keep],
      carbapenemase     = carba[keep],
      patient_type      = ptype[keep],
      transmission_type = route[keep],
      source_patient_id = src_pid[keep],
      source_episode_id = src_eid[keep],
      final_state       = state[keep],
      outcome           = rep(as.integer(outcome), length(keep))
    ))
    invisible(NULL)
  }

  patient_counter <- 0L
  episode_counter <- 0L

  # --- daily trace -----------------------------------------------------------
  # Colonised and susceptible patients present when transmission is evaluated,
  # and acquisitions that follow. Pooled across days these give the acquisition
  # rate conditional on the state of the hospital, which is a far less variable
  # quantity than the epidemic total and is what the equivalence gate compares.
  trace_col <- integer(duration)
  trace_sus <- integer(duration)
  trace_acq <- integer(duration)

  # --- admission -------------------------------------------------------------

  fill_beds <- function(day) {
    free <- which(!occupied)
    n_admit <- length(free)
    if (n_admit == 0L) return(invisible(NULL))

    n_re <- if (rp_n > 0L) sum(runif(n_admit) < params$p_readmit) else 0L
    n_re <- min(n_re, rp_n)
    n_new <- n_admit - n_re

    re_slots  <- if (n_re  > 0L) free[seq_len(n_re)] else integer(0)
    new_slots <- if (n_new > 0L) free[(n_re + 1L):n_admit] else integer(0)

    # Readmissions -----------------------------------------------------------
    if (n_re > 0L) {
      pos <- sample.int(rp_n, n_re)
      was_col <- rp_state[pos] != STATE_S

      episode_id[re_slots] <<- episode_counter + seq_len(n_re)
      episode_counter <<- episode_counter + n_re

      patient_id[re_slots] <<- rp_pid[pos]
      adm_day[re_slots]    <<- day
      ward[re_slots]       <<- sample.int(n_wards, n_re, replace = TRUE)
      state[re_slots]      <<- ifelse(was_col, STATE_C, STATE_S)
      ptype[re_slots]      <<- ifelse(was_col, TYPE_READM_C, TYPE_SUSCEPTIBLE)
      det_day[re_slots]    <<- ifelse(was_col, as.integer(day), NA_integer_)
      species[re_slots]    <<- ifelse(was_col, rp_species[pos], 0L)
      clone_risk[re_slots] <<- ifelse(was_col, rp_clone[pos], 0L)
      carba[re_slots]      <<- ifelse(was_col, rp_carba[pos], 0L)
      route[re_slots]      <<- ROUTE_NONE
      src_pid[re_slots]    <<- NA_integer_
      src_eid[re_slots]    <<- NA_integer_
      exp_disch[re_slots]  <<- day + draw_los(n_re, los_by_state[state[re_slots]])

      occupied[re_slots] <<- TRUE
      pool_remove(pos)
    }

    # New patients -----------------------------------------------------------
    if (n_new > 0L) {
      patient_id[new_slots] <<- patient_counter + seq_len(n_new)
      patient_counter <<- patient_counter + n_new
      episode_id[new_slots] <<- episode_counter + seq_len(n_new)
      episode_counter <<- episode_counter + n_new

      is_co <- runif(n_new) < params$p_co

      adm_day[new_slots]    <<- day
      ward[new_slots]       <<- sample.int(n_wards, n_new, replace = TRUE)
      state[new_slots]      <<- ifelse(is_co, STATE_C, STATE_S)
      ptype[new_slots]      <<- ifelse(is_co, TYPE_CO, TYPE_SUSCEPTIBLE)
      det_day[new_slots]    <<- ifelse(is_co, as.integer(day), NA_integer_)
      route[new_slots]      <<- ROUTE_NONE
      src_pid[new_slots]    <<- NA_integer_
      src_eid[new_slots]    <<- NA_integer_
      species[new_slots]    <<- 0L
      clone_risk[new_slots] <<- 0L
      carba[new_slots]      <<- 0L

      n_co <- sum(is_co)
      if (n_co > 0L) {
        co_slots <- new_slots[is_co]
        st <- assign_strain(n_co, params)
        species[co_slots]    <<- st$species
        clone_risk[co_slots] <<- st$clone_risk
        carba[co_slots]      <<- st$carba
      }

      exp_disch[new_slots] <<- day + draw_los(n_new, los_by_state[state[new_slots]])
      occupied[new_slots]  <<- TRUE
    }

    invisible(NULL)
  }

  # --- transmission ----------------------------------------------------------

  transmit <- function(day) {
    col <- which(occupied & state == STATE_C)
    sus <- which(occupied & state == STATE_S)
    n_col <- length(col)
    trace_col[day] <<- n_col
    trace_sus[day] <<- length(sus)
    if (n_col == 0L || length(sus) == 0L) return(invisible(NULL))

    col_ward <- ward[col]
    p_acquire <- acquisition_probability(ward[sus], col_ward, n_wards,
                                         bd, params$beta_ratio)
    u <- runif(length(sus))
    hit <- which(u < p_acquire)
    trace_acq[day] <<- length(hit)
    if (length(hit) == 0L) return(invisible(NULL))

    # Acquisitions are rare relative to the number of susceptible patients, so
    # the source is identified with a short search over colonised patients.
    for (h in hit) {
      recip <- sus[h]
      w <- ward[recip]
      target <- u[h]
      cp <- 1
      donor <- col[n_col]
      same_ward <- col_ward[n_col] == w
      for (k in seq_len(n_col)) {
        sw <- col_ward[k] == w
        cp <- cp * (if (sw) 1 - bd else 1 - bi)
        if (1 - cp > target) {
          donor <- col[k]
          same_ward <- sw
          break
        }
      }

      p_clonal <- if (same_ward) params$p_clonal_direct else params$p_clonal_indirect
      is_clonal <- runif(1) < p_clonal

      if (is_clonal) {
        route[recip]      <<- ROUTE_CLONAL
        species[recip]    <<- species[donor]
        clone_risk[recip] <<- clone_risk[donor]
        carba[recip]      <<- carba[donor]
      } else {
        route[recip] <<- ROUTE_PLASMID
        st <- inherit_plasmid(species[donor], carba[donor], params)
        species[recip]    <<- st$species
        clone_risk[recip] <<- st$clone_risk
        carba[recip]      <<- st$carba
      }

      state[recip]     <<- STATE_C
      ptype[recip]     <<- TYPE_HO
      det_day[recip]   <<- as.integer(day)
      src_pid[recip]   <<- patient_id[donor]
      src_eid[recip]   <<- episode_id[donor]
      exp_disch[recip] <<- day + draw_los(1L, params$los_c_mean)
    }

    invisible(NULL)
  }

  # --- daily steps -----------------------------------------------------------

  progress <- function(day) {
    idx <- which(occupied & state == STATE_C)
    if (length(idx) == 0L) return(invisible(NULL))
    moved <- idx[runif(length(idx)) < params$p_c_to_i]
    if (length(moved) == 0L) return(invisible(NULL))
    state[moved]     <<- STATE_I
    exp_disch[moved] <<- day + draw_los(length(moved), params$los_i_mean)
    invisible(NULL)
  }

  kill <- function(day) {
    idx <- which(occupied)
    if (length(idx) == 0L) return(invisible(NULL))
    died <- idx[runif(length(idx)) < mort_by_state[state[idx]]]
    if (length(died) == 0L) return(invisible(NULL))
    record_episodes(died, day, OUTCOME_DEAD)
    occupied[died] <<- FALSE
    invisible(NULL)
  }

  discharge <- function(day) {
    idx <- which(occupied)
    if (length(idx) == 0L) return(invisible(NULL))
    out <- idx[exp_disch[idx] <= day]
    if (length(out) == 0L) return(invisible(NULL))
    record_episodes(out, day, OUTCOME_DISCHARGED)
    pool_add(out)
    occupied[out] <<- FALSE
    invisible(NULL)
  }

  # --- run -------------------------------------------------------------------

  if (verbose) {
    cat(sprintf("Simulating %d days, census %d, %d wards, beta %.6g\n",
                duration, N, n_wards, bd))
    t0 <- Sys.time()
  }

  fill_beds(1L)

  for (day in 2L:duration) {
    transmit(day)
    progress(day)
    kill(day)
    discharge(day)
    fill_beds(day)
  }

  record_episodes(which(occupied), duration, OUTCOME_IN_HOSPITAL)

  linelist <- as.data.frame(store_take(ll), stringsAsFactors = FALSE)

  if (verbose) {
    cat(sprintf("Completed in %.2f seconds\n",
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }

  list(
    linelist      = linelist,
    summary       = summarise_run(linelist, params),
    seed          = seed,
    duration      = duration,
    target_census = N,
    trace         = list(colonised = trace_col, susceptible = trace_sus,
                         acquisitions = trace_acq)
  )
}


# -----------------------------------------------------------------------------
# Run summary
# -----------------------------------------------------------------------------

summarise_run <- function(linelist, params) {
  patient_days <- params$target_census * params$sim_duration
  n_ho <- sum(linelist$patient_type == TYPE_HO)
  list(
    total_cpe_cases = nrow(linelist),
    n_CO            = sum(linelist$patient_type == TYPE_CO),
    n_HO            = n_ho,
    n_Readm_C       = sum(linelist$patient_type == TYPE_READM_C),
    n_clonal        = sum(linelist$transmission_type == ROUTE_CLONAL),
    n_plasmid       = sum(linelist$transmission_type == ROUTE_PLASMID),
    n_final_C       = sum(linelist$final_state == STATE_C),
    n_final_I       = sum(linelist$final_state == STATE_I),
    n_dead          = sum(linelist$outcome == OUTCOME_DEAD),
    n_discharged    = sum(linelist$outcome == OUTCOME_DISCHARGED),
    n_in_hospital   = sum(linelist$outcome == OUTCOME_IN_HOSPITAL),
    patient_days    = patient_days,
    ho_rate         = n_ho / patient_days * 10000
  )
}
