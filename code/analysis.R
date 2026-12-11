# The named streams do not depend on method order or the presence of an extra
# calibration model. DGP streams occupy indices 0:6. Sharing a family stream
# pairs algorithm randomness as well as data; in particular, identical naive
# and oracle inputs give identical fits at the exact-zero-error boundary.
analysis_streams <- function(stream) {
  indices <- c(bootstrap = 100L, gps = 101L, bart = 102L, mi = 103L)
  result <- setNames(vector("list", length(indices)), names(indices))
  current <- stream
  for (i in seq_len(max(indices))) {
    current <- parallel::nextRNGSubStream(current)
    at <- which(indices == i)
    if (length(at)) result[[at]] <- current
  }
  result
}

# Shared by serial and parallel runs. Truth never enters a correction fit;
# only oracle fits receive the full generated exposure.
run_replicate <- function(s, replicate, stream, settings, spatial = NULL) {
  if (!isTRUE(s$spatial)) spatial <- NULL
  if (isTRUE(s$spatial) && isTRUE(s$compare_quadratic))
    stop("Quadratic calibration sensitivity is defined only for independent proxy errors.")
  simulated <- generate_data(s, spatial = spatial, stream = stream)
  data <- simulated$observed
  coverage <- !s$spatial
  truth <- simulated$truth_rates$population_rate
  true_contrasts <- log_contrasts(truth)$estimate
  sample_truth <- log_contrasts(simulated$truth_rates$finite_sample_rate)$estimate

  streams <- analysis_streams(stream)
  validation <- NULL
  bootstrap <- NULL
  if (s$spatial) {
    validation <- spatial_validation(data, spatial)
  } else {
    assign(".Random.seed", streams$bootstrap, envir = .GlobalEnv)
    # m-out-of-n area bootstrap (Wu et al., Supplement S.5) with
    # m = floor(4 * sqrt(n)) (126 of 1000 areas), not floor(2 * sqrt(n)) = 63:
    # with 63 areas a resample holds ~6 validated areas, so the calibration refit
    # failed ~39% of the time and the balance checks could not be met.
    # The number of bootstrap repetitions is settings$boot_draws.
    m <- min(s$n, floor(settings$boot_m_multiplier * sqrt(s$n)))
    bootstrap <- matrix(sample.int(s$n, m * settings$boot_draws, replace = TRUE), nrow = m)
  }

  record <- function(method, fit) {
    family <- if (grepl("GPS", method, fixed = TRUE)) "gps" else
      if (startsWith(method, "MI-")) "mi" else "bart"
    assign(".Random.seed", streams[[family]], envir = .GlobalEnv)
    start <- proc.time()[["elapsed"]]
    # The reference prior for the Gaussian proxy variance is an interior
    # model. An exactly deterministic classical proxy is a known boundary,
    # not a numerical fitting failure; do not force the MI expression here.
    zero_error_boundary <- startsWith(method, "MI-") && !s$berkson && s$error_sd == 0
    applicable <- !zero_error_boundary
    applicability_reason <- if (applicable) "" else
      "Exact zero residual variance is outside the interior Gaussian measurement model with reference prior p(beta,variance) proportional to 1/variance"
    fit <- if (!applicable)
      list(contrasts = add_intervals(log_contrasts(rep(NA_real_, length(doses)))),
           rates = rep(NA_real_, length(doses))) else tryCatch(fit, error = function(e) {
      message(s$name, "/", replicate, " ", method, ": ", conditionMessage(e))
      list(contrasts = add_intervals(log_contrasts(rep(NA_real_, length(doses)))),
           rates = rep(NA_real_, length(doses)), error = conditionMessage(e))
    })
    contrasts <- fit$contrasts
    point_failure <- if (!is.null(fit$point_failure)) fit$point_failure else
      ifelse(is.finite(contrasts$estimate), "", "point_estimate_unavailable")
    interval_failure <- if (!is.null(fit$interval_failure)) fit$interval_failure else
      ifelse(is.finite(contrasts$variance), "", "variance_unavailable")
    if (!coverage) interval_failure[] <- "not_evaluated_spatial_dependence"
    if (!is.null(fit$error)) {
      point_failure[] <- "fit_error"
      interval_failure[] <- "fit_error"
    }
    if (!applicable) {
      point_failure[] <- "not_applicable_zero_error_boundary"
      interval_failure[] <- "not_applicable_zero_error_boundary"
    }
    key <- data.frame(scenario = s$name, replicate = replicate, method = method)
    interval_method <- if (!applicable) "not_applicable_zero_error_boundary" else
      if (!coverage) "not_evaluated_spatial_dependence" else
      if (grepl("GPS", method, fixed = TRUE)) "m_out_of_n_area_bootstrap" else
        if (startsWith(method, "MI-")) "rubin_complete_data_sandwich" else "complete_data_sandwich"
    estimates <- cbind(key, contrasts, truth = true_contrasts,
                       finite_sample_truth = sample_truth, coverage_evaluated = coverage && applicable,
                       applicable = applicable, applicability_reason = applicability_reason,
                       zero_error_boundary = zero_error_boundary,
                       interval_method = interval_method,
                       usable_draws = if (is.null(fit$usable_draws)) NA_integer_ else fit$usable_draws,
                       balanced_draws = if (is.null(fit$balanced_draws)) NA_integer_ else fit$balanced_draws,
                       design_failed = if (is.null(fit$design_failed)) NA else fit$design_failed,
                       design_failure = if (is.null(fit$design_failure)) "" else fit$design_failure,
                       bootstrap_errors = if (is.null(fit$bootstrap_errors)) 0L else fit$bootstrap_errors,
                       bootstrap_design_failures = if (is.null(fit$bootstrap_design_failures)) NA_integer_ else fit$bootstrap_design_failures,
                       diagnostic_estimate = if (is.null(fit$diagnostic_contrasts)) NA_real_ else fit$diagnostic_contrasts$estimate,
                       diagnostic_variance = if (is.null(fit$diagnostic_contrasts)) NA_real_ else fit$diagnostic_contrasts$variance,
                       point_failure = point_failure, interval_failure = interval_failure,
                       elapsed_seconds = if (applicable) proc.time()[["elapsed"]] - start else 0,
                       error = if (is.null(fit$error)) "" else fit$error)
    list(estimates = estimates,
         rates = cbind(key, dose = doses, rate = fit$rates, truth = truth,
                       applicable = applicable, applicability_reason = applicability_reason,
                       diagnostic_rate = if (is.null(fit$diagnostic_rates)) NA_real_ else fit$diagnostic_rates,
                       finite_sample_truth = simulated$truth_rates$finite_sample_rate),
         gps = if (!is.null(fit$gps)) cbind(key, fit$gps),
         mi = if (!is.null(fit$mi)) cbind(key, fit$mi),
         mixing = if (!is.null(fit$mixing)) cbind(key, fit$mixing))
  }

  results <- list(
    record("Naive-GPS", gps_analysis(data, data$W, settings, bootstrap)),
    record("Oracle-GPS", gps_analysis(data, simulated$A, settings, bootstrap)),
    record("RC-GPS", {
      x <- if (s$spatial) calibrate_spatial(data, spatial, validation) else calibrate_ols(data)
      gps_analysis(data, x, settings, bootstrap, quadratic = FALSE)
    }),
    record("Naive-BART", bart_analysis(data, data$W, settings, coverage)),
    record("Oracle-BART", bart_analysis(data, simulated$A, settings, coverage)),
    record("MI-BART", mi_bart(data, settings, coverage, spatial = spatial, validation = validation))
  )
  if (s$compare_quadratic) {
    results <- c(results, list(
      record("RC-GPS+quadratic", gps_analysis(data, calibrate_ols(data, TRUE),
                                              settings, bootstrap, quadratic = TRUE)),
      record("MI-BART+quadratic", mi_bart(data, settings, coverage, quadratic = TRUE))
    ))
  }
  tables <- setNames(lapply(names(results[[1]]), function(table) {
    do.call(rbind, lapply(results, function(fit) fit[[table]]))
  }), names(results[[1]]))
  key <- data.frame(scenario = s$name, replicate = replicate)
  tables$potential_outcomes <- cbind(key, simulated$potential_outcomes)
  tables$generated_data <- cbind(key, simulated$generated_data)
  tables$truth_rates <- cbind(key, simulated$truth_rates)
  tables
}
