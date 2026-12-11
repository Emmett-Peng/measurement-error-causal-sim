# One registry governs the complete study, its launch manifest and its reports.
# The three intervention doses are ordered control, middle, treated.
doses <- c(5.9, 6.8, 7.7)
contrast_weights <- rbind(theta = c(-1, 0, 1), delta = c(-0.5, 1, -0.5))

exposure_effect <- function(a, curved, effect_scale = 1) {
  if (length(effect_scale) != 1L || !is.finite(effect_scale)) stop("effect_scale must be finite.")
  if (!curved) return(effect_scale * (0.05 * (a - 7)))
  h <- function(x) 0.25 * (x - 8) - 0.75 * cos(pi * (x - 6) / 4)
  effect_scale * (0.05 * (doses[3] - doses[1]) * (h(a) - h(7)) / (h(doses[3]) - h(doses[1])))
}

simulation_settings <- function(profile = "production") {
  settings <- list(
    profile = profile, code_version = "pooled-bart-fixed-tuning-bootstrap", replicates = 500L, seed = 731113L,
    gps_trees = 500L, gps_tree_candidates = c(50L, 100L, 200L, 500L),
    gps_calipers = seq(0.1, 2, 0.1), gps_weights = seq(0.1, 1, 0.1),
    gps_min_ess = 5, gps_balance_threshold = 0.10,
    gps_local_balance_threshold = 0.20, gps_require_balance = TRUE,
    gps_grid_domain = "evaluation", bandwidth = 0.30,
    # BART local-linear bandwidth (Naive, Oracle and MI-BART alike).
    # Chosen from a sensitivity run (0.3, 0.4, 0.5, 0.6, 0.8 in five settings):
    # RMSE of both contrasts falls as the bandwidth widens, with little gain
    # past 0.5-0.6, while the curvature bias and its coverage deteriorate at 0.8.
    # It is a fixed design constant, not data-adaptive. GPS smoothing keeps 0.30.
    bart_bandwidth = 0.50,
    # Production: 100 repetitions. A GPS interval uses every resample that gives
    # a finite estimate and needs at least 2 of them for a variance; there is no
    # minimum share of usable resamples (boot_min_fraction = 0).
    # The per-dataset m rule is specified in analysis.R.
    boot_draws = 100L, boot_min_fraction = 0,
    # GPS bootstrap: m = floor(boot_m_multiplier * sqrt(n)), the
    # c * sqrt(n) form of Wu et al.'s m-out-of-n bootstrap, with c = 4 (126 of
    # 1000 areas; c = 2 gave 63, too few); tuning fixed at the
    # full-sample selection; no balance gate on the interval (balanced refits are
    # still counted as a diagnostic).
    boot_m_multiplier = 4, boot_fixed_tuning = TRUE, boot_require_balance = FALSE,
    bart_trees = 50L, bart_cuts = 24L, bart_cut_rule = "quantile",
    bart_burn = 300L, bart_draws = 200L, bart_thin = 1L,
    # More retained MI draws address the short-chain limitation of the earlier
    # diagnostic runs. ESS and MCSE must still be reviewed; length alone does
    # not certify convergence. These are sweeps of the one-area joint sampler.
    mi_burn = 1000L, mi_draws = 1000L, mi_thin = 10L
  )
  if (profile == "pilot") {
    # I/O and implementation checks only; these settings are not study results.
    settings$gps_trees <- 30L
    settings$gps_tree_candidates <- 30L
    settings$gps_calipers <- c(0.15, 0.25, 0.40)
    settings$gps_weights <- c(0.25, 0.50, 0.75, 1)
    settings$boot_draws <- 6L
    settings$bart_trees <- 15L
    settings$bart_burn <- 25L
    settings$bart_draws <- 20L
    settings$mi_burn <- 30L
    settings$mi_draws <- 4L
    settings$mi_thin <- 3L
  } else if (profile == "source_numerics") {
    settings$bart_trees <- 200L
    settings$bart_cuts <- 100L
    settings$bart_cut_rule <- "uniform"
    settings$bart_burn <- 1000L
    settings$bart_draws <- 1000L
    settings$bart_thin <- 10L
    settings$mi_burn <- 1000L
    settings$mi_draws <- 1000L
    settings$mi_thin <- 10L
    # Matching numerical defaults is not an assertion that this one-area
    # transition kernel equals the original paper's nested implementation.
  } else if (profile != "production") {
    stop("profile must be production, pilot, or source_numerics.")
  }
  settings
}

scenario <- function(name, n = 1000L, curved = FALSE, spatial = FALSE,
                     berkson = FALSE, error_sd = NULL, q = 0, kappa = 0,
                     gamma = 0, compare_quadratic = FALSE,
                     exposure_conf_scale = 0.25, outcome_quad = 0,
                     effect_scale = 1, validation_fraction = 0.1,
                     proxy_c3 = 0, exposure_resid_sd = NULL, reliability = 0.5,
                     design_block = "core", comparator = "", question = "") {
  if (is.null(exposure_resid_sd))
    exposure_resid_sd <- sqrt(1.8 - 0.8 * exposure_conf_scale^2)
  if (is.null(error_sd)) error_sd <- exposure_resid_sd *
    sqrt(if (berkson) 1 - reliability else (1 - reliability) / reliability)
  # When an explicit error SD is supplied, record the implied reliability.
  reliability <- if (berkson) 1 - (error_sd / exposure_resid_sd)^2 else
    exposure_resid_sd^2 / (exposure_resid_sd^2 + error_sd^2)
  numeric_parameters <- c(n, error_sd, q, kappa, gamma, exposure_conf_scale,
                          outcome_quad, effect_scale, validation_fraction,
                          proxy_c3, exposure_resid_sd, reliability)
  if (any(!is.finite(numeric_parameters)) || n < 2 || n != as.integer(n) ||
      error_sd < 0 || exposure_conf_scale < 0 || exposure_resid_sd <= 0 ||
      outcome_quad >= 0.5 || validation_fraction <= 0 || validation_fraction > 1 ||
      round(n * validation_fraction) < 1 || reliability <= 0 || reliability > 1 ||
      (berkson && spatial))
    stop("Invalid DGP parameters or unsupported spatial Berkson combination.")
  # The covariate-dependent baseline cancels from both log-rate contrasts.
  truth <- drop(contrast_weights %*% exposure_effect(doses, curved, effect_scale))
  data.frame(
    name, n, curved, spatial, berkson, error_sd, q, kappa, gamma, compare_quadratic,
    exposure_conf_scale, outcome_quad, effect_scale, validation_fraction,
    proxy_c3, exposure_resid_sd, reliability, design_block, comparator, question,
    response_shape = if (curved) "curved" else "linear",
    overlap = if (exposure_conf_scale == 0.25) "better" else if (exposure_conf_scale == 1) "poorer" else "custom",
    error_family = if (berkson) "berkson" else if (error_sd == 0) "exact_zero" else "classical",
    error_dependence = if (spatial) "spatial" else "independent",
    reliability_definition = if (berkson) "Var(W-shift|C)/Var(A|C)" else
      if (gamma == 0) "Var(A|C)/(Var(A|C)+Var(W-A-shift|C))" else
      "Var(A|C)/(Var(A|C)+E[Var(W-A-shift|C)])",
    mi_applicable = berkson || error_sd > 0,
    interval_scope = if (spatial) "point_estimation_only" else "intervals_evaluated",
    truth_theta = unname(truth["theta"]), truth_delta = unname(truth["delta"]),
    stringsAsFactors = FALSE
  )
}

core_id <- function(curved, exposure_conf_scale, outcome_quad, reliability, spatial) {
  paste("core", if (curved) "curved" else "linear",
        if (exposure_conf_scale == 0.25) "better" else "poorer",
        if (outcome_quad == 0) "q0" else "q1",
        paste0("r", round(100 * reliability)), if (spatial) "spatial" else "iid", sep = "_")
}

build_scenarios <- function() {
  factorial <- expand.grid(curved = c(FALSE, TRUE), exposure_conf_scale = c(0.25, 1),
                           outcome_quad = c(0, 0.1), reliability = c(0.8, 0.5),
                           spatial = c(FALSE, TRUE), KEEP.OUT.ATTRS = FALSE,
                           stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(factorial)), function(i) {
    x <- as.list(factorial[i, ])
    id <- do.call(core_id, x)
    anchor <- core_id(x$curved, 0.25, 0, 0.5, FALSE)
    do.call(scenario, c(list(name = id, design_block = "core", comparator = anchor,
      question = "Joint factorial assessment of response shape, overlap, prognostic complexity, error magnitude and spatial error dependence"), x))
  })
  for (curved in c(FALSE, TRUE)) {
    shape <- if (curved) "curved" else "linear"
    anchor <- core_id(curved, 0.25, 0, 0.5, FALSE)
    changes <- list(
      validation30 = list(validation_fraction = 0.30),
      n500 = list(n = 500L),
      n2000 = list(n = 2000L),
      berkson = list(berkson = TRUE),
      proxy_quadratic = list(q = 1, compare_quadratic = TRUE),
      signal3 = list(effect_scale = 3),
      heteroscedastic = list(gamma = 1)
    )
    questions <- c(
      validation30 = "Effect of validation information: 30% versus 10% with identical complete data",
      n500 = "Effect of fewer independent areas: 500 versus 1000",
      n2000 = "Effect of more independent areas: 2000 versus 1000",
      berkson = "Berkson versus classical error at equal latent-exposure variance and squared conditional correlation, not equal absolute error variance",
      proxy_quadratic = "Misspecified linear calibration versus an explicitly quadratic calibration alternative",
      signal3 = "Effect of increasing the causal response signal threefold",
      heteroscedastic = "Effect of covariate-dependent proxy variance with equal average error variance"
    )
    for (mechanism in names(changes)) rows[[length(rows) + 1L]] <-
      do.call(scenario, c(list(name = paste("sens", shape, mechanism, sep = "_"),
                               curved = curved, design_block = "sensitivity",
                               comparator = anchor, question = questions[[mechanism]]),
                          changes[[mechanism]]))
    rows[[length(rows) + 1L]] <- scenario(
      paste("boundary", shape, "zero_error", sep = "_"), curved = curved,
      error_sd = 0, design_block = "boundary", comparator = anchor,
      question = "Exact-zero-error implementation control: naive/oracle identity; MI variance model is not applicable"
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

validate_scenarios <- function(registry = scenarios) {
  required <- c("name", "n", "curved", "spatial", "berkson", "error_sd", "q",
                "kappa", "gamma", "compare_quadratic", "exposure_conf_scale",
                "outcome_quad", "effect_scale", "validation_fraction", "proxy_c3",
                "exposure_resid_sd", "reliability", "design_block", "comparator")
  if (!all(required %in% names(registry)) || !nrow(registry) || anyDuplicated(registry$name))
    stop("The scenario registry is incomplete or contains duplicate names.")
  numeric <- c("n", "error_sd", "q", "kappa", "gamma", "exposure_conf_scale",
               "outcome_quad", "effect_scale", "validation_fraction", "proxy_c3",
               "exposure_resid_sd", "reliability")
  if (any(!is.finite(as.matrix(registry[numeric]))) || any(registry$n < 2) ||
      any(registry$n != as.integer(registry$n)) || any(registry$error_sd < 0) ||
      any(registry$exposure_conf_scale < 0) || any(registry$exposure_resid_sd <= 0) ||
      any(registry$outcome_quad >= 0.5) || any(registry$validation_fraction <= 0) ||
      any(registry$validation_fraction > 1) ||
      any(round(registry$n * registry$validation_fraction) < 1) ||
      any(registry$reliability <= 0 | registry$reliability > 1) ||
      any(registry$berkson & registry$spatial)) stop("Invalid values in the scenario registry.")
  # Protect the common latent exposure distribution across mechanism changes.
  if (any(abs(0.8 * registry$exposure_conf_scale^2 + registry$exposure_resid_sd^2 - 1.8) > 1e-12))
    stop("All registered scenarios must preserve marginal Var(A)=1.8.")
  parameter_columns <- setdiff(required, c("name", "design_block", "comparator"))
  if (anyDuplicated(registry[parameter_columns])) stop("Duplicate parameter configurations in registry.")
  invisible(TRUE)
}

scenarios <- build_scenarios()
validate_scenarios(scenarios)
scenario_catalog <- scenarios

required_packages <- function() {
  minimum <- c(gbm = "2.2.2", dbarts = "0.9-34")
  versions <- minimum
  for (pkg in names(minimum)) {
    if (!requireNamespace(pkg, quietly = TRUE) || packageVersion(pkg) < minimum[[pkg]])
      stop(sprintf("Install %s >= %s in this R environment.", pkg, minimum[[pkg]]))
    versions[[pkg]] <- as.character(packageVersion(pkg))
  }
  versions
}
