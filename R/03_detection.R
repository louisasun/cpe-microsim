# =============================================================================
# CPE microsimulation: outbreak detection analysis
# =============================================================================
#
# Three detection methods are applied post hoc to the same simulated linelist, so
# that none of them influences transmission and the comparison between them is
# made under identical epidemiological conditions.
#
#   Strategy 1  two or more cases sharing species and carbapenemase, on the same
#               ward, within 7 days. The strict rule, and the one hospitals run.
#   Strategy 2  the same phenotypic match, any ward, within 30 days. A liberal
#               rule, reported as a sensitivity analysis on the comparator.
#   WGS         cases linked by the true genetic transmission chain, taken as
#               fully accurate by design and limited only by turnaround time.
#
# The analysis distinguishes three levels of grouping:
#
#   True outbreak         all cases descending from one importation, however long
#                         the chain runs.
#   Operational segment   the portion of a true outbreak in which consecutive
#                         cases fall within the gap threshold. This is the unit
#                         infection prevention and control can act on, and it is
#                         the denominator for detection.
#   Perceived cluster     what a detection method actually groups together, which
#                         may correspond to a segment, merge several, include
#                         unrelated cases, or be spurious.
#
# Each perceived cluster is classified against the segments:
#
#   correctly linked      one segment, no unrelated cases
#   incorrectly linked    one segment, plus unrelated cases
#   merged                more than one segment
#   pseudo                no segment: every case unrelated
#   missed                a segment no cluster detected
#
# A cluster is recognised on the day the second case's result returns, which is
# the case detection day plus the method's turnaround time. Both phenotypic
# strategies operate on a fixed four-day culture processing window. WGS turnaround
# is measured from the same specimen day, so a genomic result cannot precede the
# culture result it depends on and four days is the operational floor.
# =============================================================================


DETECTION_PARAMS <- list(

  # Strategy 1: same phenotype, same ward, within 7 days
  strategy1_window    = 7L,
  strategy1_same_ward = TRUE,
  strategy1_tat       = 4L,

  # Strategy 2: same phenotype, any ward, within 30 days
  strategy2_window    = 30L,
  strategy2_same_ward = FALSE,
  strategy2_tat       = 4L,

  # Gap thresholds defining operational segments, days
  gap_threshold_primary   = 30L,
  gap_threshold_secondary = 60L,

  # Surge trigger: this many cases on one ward within this many days
  surge_threshold = 5L,
  surge_window    = 7L,

  # A cluster running beyond this many days triggers a point-prevalence survey
  prolonged_days = 60L
)

DETECTION_METHODS <- c("strategy1", "strategy2", "wgs")


# -----------------------------------------------------------------------------
# Level 1: true outbreaks
# -----------------------------------------------------------------------------
# Each case is traced back through its recorded source to the importation that
# began its chain. Cases sharing a root form one true outbreak.

build_true_outbreaks <- function(linelist) {
  n <- nrow(linelist)
  if (n == 0L) return(integer(0))

  self   <- paste(linelist$patient_id, linelist$episode_id, sep = "_")
  source <- paste(linelist$source_patient_id, linelist$source_episode_id, sep = "_")
  parent <- match(source, self)
  parent[is.na(linelist$source_patient_id)] <- NA_integer_

  root <- seq_len(n)
  for (step in seq_len(n + 1L)) {
    nxt <- parent[root]
    moving <- !is.na(nxt)
    if (!any(moving)) break
    if (step > n) stop("Transmission chain did not resolve to a root; check the linelist.")
    root[moving] <- nxt[moving]
  }

  root
}


# -----------------------------------------------------------------------------
# Level 2: operational segments
# -----------------------------------------------------------------------------
# Within a true outbreak, cases are ordered by detection day and split wherever
# consecutive cases are further apart than the gap threshold. Runs of two or more
# cases are the segments; an isolated case is sporadic.

build_operational_segments <- function(linelist, root, gap_threshold) {
  n <- length(root)
  if (n == 0L) return(empty_segments())

  ord  <- order(root, linelist$detection_day)
  r    <- root[ord]
  days <- linelist$detection_day[ord]

  cut <- c(TRUE, r[-1L] != r[-n] | (days[-1L] - days[-n]) > gap_threshold)
  grp <- cumsum(cut)

  cases_by_grp <- split(ord, grp)
  sizes <- lengths(cases_by_grp)
  keep <- which(sizes >= 2L)
  if (length(keep) == 0L) return(empty_segments())

  cases <- unname(cases_by_grp[keep])
  ho <- linelist$patient_type == TYPE_HO

  list(
    n       = length(cases),
    cases   = cases,
    n_cases = as.integer(sizes[keep]),
    n_ho    = vapply(cases, function(ci) sum(ho[ci]), integer(1)),
    first   = vapply(cases, function(ci) min(linelist$detection_day[ci]), numeric(1)),
    last    = vapply(cases, function(ci) max(linelist$detection_day[ci]), numeric(1))
  )
}

empty_segments <- function() {
  list(n = 0L, cases = list(), n_cases = integer(0), n_ho = integer(0),
       first = numeric(0), last = numeric(0))
}


# -----------------------------------------------------------------------------
# Level 3: perceived clusters
# -----------------------------------------------------------------------------

# Cases matching on species and carbapenemase, optionally on ward, form one
# cluster where consecutive cases fall within the window. Ordering within a
# matching group by detection day makes this a run-length problem: any pair
# spanning a gap wider than the window is itself wider than the window, so the
# clusters are exactly the maximal runs.
phenotypic_cluster <- function(linelist, window, same_ward, tat) {
  n <- nrow(linelist)
  if (n < 2L) return(empty_clusters())

  key <- if (same_ward) {
    linelist$species * 1000000L + linelist$carbapenemase * 10000L + linelist$ward
  } else {
    linelist$species * 1000000L + linelist$carbapenemase * 10000L
  }

  ord  <- order(key, linelist$detection_day)
  k    <- key[ord]
  days <- linelist$detection_day[ord]

  cut <- c(TRUE, k[-1L] != k[-n] | (days[-1L] - days[-n]) > window)
  grp <- cumsum(cut)

  cases_by_grp <- split(ord, grp)
  keep <- which(lengths(cases_by_grp) >= 2L)
  if (length(keep) == 0L) return(empty_clusters())

  cases <- unname(cases_by_grp[keep])
  det <- vapply(cases, function(ci) {
    sort(linelist$detection_day[ci])[2L] + tat
  }, numeric(1))

  list(n = length(cases), cases = cases, detection_day = det)
}

# WGS resolves the transmission chain exactly, so each operational segment is
# recognised as itself. Turnaround time is the only limit on how early.
wgs_cluster <- function(segments, linelist, tat) {
  if (segments$n == 0L) return(empty_clusters())
  det <- vapply(segments$cases, function(ci) {
    sort(linelist$detection_day[ci])[2L] + tat
  }, numeric(1))
  list(n = segments$n, cases = segments$cases, detection_day = det)
}

empty_clusters <- function() {
  list(n = 0L, cases = list(), detection_day = numeric(0))
}


# -----------------------------------------------------------------------------
# Matching clusters to segments
# -----------------------------------------------------------------------------

match_clusters_to_segments <- function(clusters, segments, linelist, tat) {
  n <- nrow(linelist)

  case_to_seg <- rep(NA_integer_, n)
  if (segments$n > 0L) {
    for (s in seq_len(segments$n)) case_to_seg[segments$cases[[s]]] <- s
  }

  detected <- logical(segments$n)
  seg_det_day <- rep(NA_real_, segments$n)
  classification <- character(clusters$n)

  if (clusters$n > 0L) {
    for (ci in seq_len(clusters$n)) {
      cases <- clusters$cases[[ci]]
      sids <- case_to_seg[cases]
      n_sporadic <- sum(is.na(sids))
      present <- sids[!is.na(sids)]

      if (length(present) > 0L) {
        tab <- table(present)
        hit <- as.integer(names(tab))[tab >= 2L]
        for (sid in hit) {
          detected[sid] <- TRUE
          seg_cases <- cases[!is.na(sids) & sids == sid]
          day <- sort(linelist$detection_day[seg_cases])[2L] + tat
          if (is.na(seg_det_day[sid]) || day < seg_det_day[sid]) seg_det_day[sid] <- day
        }
        n_segs <- length(tab)
      } else {
        n_segs <- 0L
      }

      classification[ci] <- if (n_segs == 0L) "pseudo"
        else if (n_segs == 1L && n_sporadic == 0L) "correctly_linked"
        else if (n_segs == 1L) "incorrectly_linked"
        else "merged"
    }
  }

  list(detected = detected, seg_detection_day = seg_det_day,
       classification = classification, case_to_segment = case_to_seg)
}


# -----------------------------------------------------------------------------
# Effectiveness
# -----------------------------------------------------------------------------
# An acquisition is counted as preventable when it occurs after the day the
# segment containing it was recognised: had the cluster been acted on when it was
# recognised, that acquisition would not have followed.

calculate_effectiveness <- function(segments, linelist, detected, seg_det_day) {
  if (segments$n == 0L) return(empty_effectiveness())

  is_ho    <- linelist$patient_type == TYPE_HO
  is_inf   <- linelist$final_state == STATE_I
  is_dead  <- linelist$outcome == OUTCOME_DEAD
  det_day  <- linelist$detection_day
  disch    <- linelist$discharge_day

  prev_ho <- 0L; prev_inf <- 0L; prev_deaths <- 0L; prev_deaths_inf <- 0L
  total_ho <- sum(segments$n_ho)
  delays <- numeric(0); cases_at_det <- numeric(0)
  active_src <- numeric(0); prev_per_seg <- numeric(0)

  for (s in which(detected)) {
    ci <- segments$cases[[s]]
    d <- seg_det_day[s]

    delays <- c(delays, d - segments$first[s])
    seen <- det_day[ci] <= d
    cases_at_det <- c(cases_at_det, sum(seen))
    active_src <- c(active_src,
                    sum(seen & (is.na(disch[ci]) | disch[ci] == 0 | disch[ci] > d)))

    after <- is_ho[ci] & det_day[ci] > d
    n_after <- sum(after)
    prev_ho <- prev_ho + n_after
    prev_per_seg <- c(prev_per_seg, n_after)
    if (n_after > 0L) {
      ai <- ci[after]
      prev_inf <- prev_inf + sum(is_inf[ai])
      prev_deaths <- prev_deaths + sum(is_dead[ai])
      # Only deaths in the infected state carry excess hazard attributable to
      # CPE. The colonised and susceptible daily hazards are equal, so averting
      # a colonised-state acquisition averts no death.
      prev_deaths_inf <- prev_deaths_inf + sum(is_dead[ai] & is_inf[ai])
    }
  }

  m <- function(x) if (length(x) > 0L) mean(x) else 0
  md <- function(x) if (length(x) > 0L) median(x) else 0

  list(
    n_segments = segments$n,
    n_detected = sum(detected),
    detection_rate = sum(detected) / segments$n,
    preventable_ho_total = prev_ho,
    preventable_ho_mean = m(prev_per_seg),
    preventable_infections = prev_inf,
    preventable_deaths = prev_deaths,
    preventable_deaths_infected = prev_deaths_inf,
    overall_prevention_rate = if (total_ho > 0L) prev_ho / total_ho else 0,
    preventable_infection_rate = if (prev_ho > 0L) prev_inf / prev_ho else 0,
    preventable_death_rate = if (prev_ho > 0L) prev_deaths / prev_ho else 0,
    detection_delay_mean = m(delays),
    detection_delay_median = md(delays),
    cases_at_detection_mean = m(cases_at_det),
    active_sources_mean = m(active_src)
  )
}

empty_effectiveness <- function() {
  list(n_segments = 0L, n_detected = 0L, detection_rate = 0,
       preventable_ho_total = 0L, preventable_ho_mean = 0,
       preventable_infections = 0L, preventable_deaths = 0L,
       preventable_deaths_infected = 0L, overall_prevention_rate = 0,
       preventable_infection_rate = 0, preventable_death_rate = 0,
       detection_delay_mean = 0, detection_delay_median = 0,
       cases_at_detection_mean = 0, active_sources_mean = 0)
}


# -----------------------------------------------------------------------------
# Accuracy
# -----------------------------------------------------------------------------
# Cluster durations drive the infection prevention cost downstream, because a
# cluster under investigation consumes staff time for as long as it stays open.

calculate_accuracy <- function(clusters, segments, linelist, classification,
                               detected, case_to_seg) {

  dur <- numeric(clusters$n)
  n_spor <- integer(clusters$n)
  if (clusters$n > 0L) {
    for (ci in seq_len(clusters$n)) {
      cases <- clusters$cases[[ci]]
      d <- linelist$detection_day[cases]
      dur[ci] <- max(d) - min(d)
      n_spor[ci] <- sum(is.na(case_to_seg[cases]))
    }
  }

  pick <- function(cls) dur[classification == cls]
  m <- function(x) if (length(x) > 0L) mean(x) else 0
  s <- function(x) if (length(x) > 1L) sd(x) else 0

  missed <- if (segments$n > 0L) which(!detected) else integer(0)

  list(
    n_correctly_linked   = sum(classification == "correctly_linked"),
    n_incorrectly_linked = sum(classification == "incorrectly_linked"),
    n_merged             = sum(classification == "merged"),
    n_pseudo             = sum(classification == "pseudo"),
    n_missed             = length(missed),
    sporadics_in_incorrectly = sum(n_spor[classification == "incorrectly_linked"]),
    sporadics_in_merged      = sum(n_spor[classification == "merged"]),
    correctly_linked_duration_mean   = m(pick("correctly_linked")),
    correctly_linked_duration_sd     = s(pick("correctly_linked")),
    incorrectly_linked_duration_mean = m(pick("incorrectly_linked")),
    incorrectly_linked_duration_sd   = s(pick("incorrectly_linked")),
    merged_duration_mean             = m(pick("merged")),
    merged_duration_sd               = s(pick("merged")),
    pseudo_duration_mean             = m(pick("pseudo")),
    pseudo_duration_sd               = s(pick("pseudo")),
    pseudo_size_mean = m(lengths(clusters$cases)[classification == "pseudo"]),
    missed_size_mean = m(segments$n_cases[missed]),
    missed_duration_mean = m(segments$last[missed] - segments$first[missed]),
    missed_ho_mean = m(segments$n_ho[missed])
  )
}


# -----------------------------------------------------------------------------
# Triggers
# -----------------------------------------------------------------------------
# Two responses are triggered independently of the detection algorithm: a surge
# response when cases concentrate on one ward, and a point-prevalence survey when
# a cluster runs on beyond the prolonged threshold.

triggers_surge <- function(cases, linelist, threshold, window) {
  if (length(cases) < threshold) return(FALSE)
  by_ward <- split(linelist$detection_day[cases], linelist$ward[cases])
  for (days in by_ward) {
    days <- sort(days[!is.na(days) & days > 0])
    k <- length(days)
    if (k < threshold) next
    if (any(days[threshold:k] - days[1:(k - threshold + 1L)] <= window)) return(TRUE)
  }
  FALSE
}

calc_triggers <- function(case_sets, linelist, params) {
  n_surges <- 0L; n_prolonged <- 0L
  for (cases in case_sets) {
    if (triggers_surge(cases, linelist, params$surge_threshold, params$surge_window)) {
      n_surges <- n_surges + 1L
    }
    d <- linelist$detection_day[cases]
    if (max(d) - min(d) > params$prolonged_days) n_prolonged <- n_prolonged + 1L
  }
  list(n_surges = n_surges, n_prolonged = n_prolonged)
}


# -----------------------------------------------------------------------------
# One method
# -----------------------------------------------------------------------------

analyse_method <- function(clusters, segments, linelist, tat, trigger_on_segments,
                           params = DETECTION_PARAMS) {
  m <- match_clusters_to_segments(clusters, segments, linelist, tat)
  list(
    effectiveness = calculate_effectiveness(segments, linelist, m$detected,
                                            m$seg_detection_day),
    accuracy = calculate_accuracy(clusters, segments, linelist, m$classification,
                                  m$detected, m$case_to_segment),
    triggers = calc_triggers(
      if (trigger_on_segments) segments$cases else clusters$cases,
      linelist, params
    )
  )
}


# -----------------------------------------------------------------------------
# Entry points
# -----------------------------------------------------------------------------

# The transmission chain, the operational segments and both phenotypic strategies
# are independent of WGS turnaround time. They are computed once per linelist and
# reused across turnaround times.
prepare_detection <- function(linelist, params = DETECTION_PARAMS) {
  root <- build_true_outbreaks(linelist)
  segments <- build_operational_segments(linelist, root, params$gap_threshold_primary)

  cl1 <- phenotypic_cluster(linelist, params$strategy1_window,
                            params$strategy1_same_ward, params$strategy1_tat)
  cl2 <- phenotypic_cluster(linelist, params$strategy2_window,
                            params$strategy2_same_ward, params$strategy2_tat)

  list(
    root = root,
    segments = segments,
    strategy1 = analyse_method(cl1, segments, linelist, params$strategy1_tat,
                               FALSE, params),
    strategy2 = analyse_method(cl2, segments, linelist, params$strategy2_tat,
                               FALSE, params),
    n_true_outbreaks = sum(tabulate(match(root, unique(root))) >= 2L),
    n_segments = segments$n,
    params = params
  )
}

#' Detection results for one linelist at one WGS turnaround time.
run_detection_analysis <- function(linelist, wgs_tat, params = DETECTION_PARAMS,
                                   prep = NULL) {
  if (is.null(prep)) prep <- prepare_detection(linelist, params)
  cl_wgs <- wgs_cluster(prep$segments, linelist, wgs_tat)
  list(
    strategy1 = prep$strategy1,
    strategy2 = prep$strategy2,
    wgs = analyse_method(cl_wgs, prep$segments, linelist, wgs_tat, TRUE, params),
    n_true_outbreaks = prep$n_true_outbreaks,
    n_segments = prep$n_segments,
    wgs_tat = wgs_tat
  )
}

#' Detection results for one linelist at every requested turnaround time.
run_detection_all_tats <- function(linelist, tats, params = DETECTION_PARAMS) {
  prep <- prepare_detection(linelist, params)
  out <- lapply(tats, function(tat) run_detection_analysis(linelist, tat, params, prep))
  names(out) <- as.character(tats)
  out
}
