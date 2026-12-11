# One row per scenario, method and contrast. Coverage is a percentage and
# its MCSE is in percentage points. Denominators are saved for each metric.
summarize_group <- function(data, planned) {
  # Applicability is distinct from an attempted fit that failed.
  applicable <- if ("applicable" %in% names(data)) data$applicable %in% TRUE else rep(TRUE, nrow(data))
  n_applicable <- sum(applicable)
  coverage_eligible <- applicable & data$coverage_evaluated %in% TRUE
  n_coverage_eligible <- sum(coverage_eligible)
  successful <- applicable & is.finite(data$estimate)
  error <- data$estimate[successful] - data$truth[successful]
  n_est <- length(error)
  rmse <- if (n_est) sqrt(mean(error^2)) else NA_real_
  rmse_mcse <- NA_real_
  if (n_est > 1L) {
    rmse_mcse <- if (rmse == 0) 0 else sd(error^2) / (2 * sqrt(n_est) * rmse)
  }
  coverage <- coverage_mcse <- n_ci <- missing_ci <- n_covered <- NA_real_
  interval_yield <- covered_yield <- ci_subset_bias <- ci_subset_sd <- mean_width <- NA_real_
  valid_ci <- rep(FALSE, nrow(data))
  conditional_coverage <- NA
  if (n_coverage_eligible > 0L) {
    valid_ci <- successful & coverage_eligible & is.finite(data$lower) & is.finite(data$upper) &
      data$lower <= data$upper
    n_ci <- sum(valid_ci)
    missing_ci <- n_coverage_eligible - n_ci
    conditional_coverage <- missing_ci > 0
    interval_yield <- 100 * n_ci / n_coverage_eligible
    n_covered <- 0L
    if (n_ci) {
      covered <- data$lower[valid_ci] <= data$truth[valid_ci] &
        data$truth[valid_ci] <= data$upper[valid_ci]
      p <- mean(covered)
      n_covered <- sum(covered)
      coverage <- 100 * p
      coverage_mcse <- 100 * sqrt(p * (1 - p) / n_ci)
      ci_subset_error <- data$estimate[valid_ci] - data$truth[valid_ci]
      ci_subset_bias <- mean(ci_subset_error)
      ci_subset_sd <- if (n_ci > 1L) sd(ci_subset_error) else NA_real_
      mean_width <- mean(data$upper[valid_ci] - data$lower[valid_ci])
    }
    covered_yield <- 100 * n_covered / n_coverage_eligible
  } else if (!n_applicable) {
    n_ci <- missing_ci <- n_covered <- 0L
  }
  empirical_sd <- if (n_est > 1L) sd(error) else NA_real_
  valid_se <- valid_ci & is.finite(data$se) & data$se >= 0
  mean_se <- if (any(valid_se)) mean(data$se[valid_se]) else NA_real_
  diagnostic_error <- if ("diagnostic_estimate" %in% names(data))
    data$diagnostic_estimate - data$truth else rep(NA_real_, nrow(data))
  diagnostic_error <- diagnostic_error[applicable & is.finite(diagnostic_error)]
  n_diagnostic <- length(diagnostic_error)
  key <- data[1, c("scenario", "method", "contrast", "truth", "coverage_evaluated")]
  key$coverage_evaluated <- n_coverage_eligible > 0L
  data.frame(
    key,
    planned_replicates = planned, completed_replicates = nrow(data),
    unrun_replicates = planned - nrow(data),
    applicable_replicates = n_applicable, not_applicable = nrow(data) - n_applicable,
    applicability_reason = if ("applicability_reason" %in% names(data))
      paste(unique(data$applicability_reason[!applicable & !is.na(data$applicability_reason) & nzchar(data$applicability_reason)]), collapse = "; ") else "",
    coverage_eligible_replicates = n_coverage_eligible,
    fit_errors = sum(applicable & !is.na(data$error) & nzchar(data$error)),
    n_estimates = n_est, missing_estimates = n_applicable - n_est,
    conditional_estimates = n_est < n_applicable,
    bias = if (n_est) mean(error) else NA_real_,
    bias_mcse = if (n_est > 1L) sd(error) / sqrt(n_est) else NA_real_,
    rmse = rmse, rmse_mcse = rmse_mcse,
    n_diagnostic = n_diagnostic,
    diagnostic_bias = if (n_diagnostic) mean(diagnostic_error) else NA_real_,
    diagnostic_rmse = if (n_diagnostic) sqrt(mean(diagnostic_error^2)) else NA_real_,
    empirical_sd = empirical_sd, mean_se = mean_se, n_standard_errors = sum(valid_se),
    se_sd_ratio = if (is.finite(empirical_sd) && empirical_sd > 0) mean_se / empirical_sd else NA_real_,
    ci_subset_bias = ci_subset_bias, ci_subset_sd = ci_subset_sd,
    mean_interval_width = mean_width,
    mean_elapsed_seconds = if ("elapsed_seconds" %in% names(data) && n_applicable) mean(data$elapsed_seconds[applicable]) else NA_real_,
    design_failures = if ("design_failed" %in% names(data)) sum(applicable & data$design_failed %in% TRUE) else NA_integer_,
    n_intervals = n_ci, missing_intervals = missing_ci,
    n_covered = n_covered, interval_yield_pct = interval_yield,
    covered_per_completed_pct = covered_yield,
    covered_per_applicable_pct = covered_yield,
    conditional_coverage = conditional_coverage, coverage_pct = coverage,
    coverage_mcse_pp = coverage_mcse
  )
}

format_performance_report <- function(performance, checkpoint_count) {
  with_mcse <- function(estimate, mcse, digits = 4L) {
    number_format <- paste0("%.", digits, "f")
    paste0(sprintf(number_format, estimate), " (", sprintf(number_format, mcse), ")")
  }
  estimate_flag <- ifelse(performance$conditional_estimates, "*", "")
  coverage_flag <- ifelse(performance$conditional_coverage %in% TRUE, "*", "")
  table <- data.frame(
    Scenario = performance$scenario,
    Method = performance$method,
    Contrast = performance$contrast,
    Truth = sprintf("%.4f", performance$truth),
    Mean = paste0(sprintf("%.4f", performance$truth + performance$bias), estimate_flag),
    `Bias (MCSE)` = paste0(with_mcse(performance$bias, performance$bias_mcse), estimate_flag),
    `RMSE (MCSE)` = paste0(with_mcse(performance$rmse, performance$rmse_mcse), estimate_flag),
    `Emp. SD` = sprintf("%.4f", performance$empirical_sd),
    `Mean SE` = sprintf("%.4f", performance$mean_se),
    `SE/SD` = sprintf("%.3f", performance$se_sd_ratio),
    `Coverage % (MCSE pp)` = paste0(with_mcse(performance$coverage_pct,
                                              performance$coverage_mcse_pp, 1L), coverage_flag),
    `Done/plan` = paste(performance$completed_replicates, performance$planned_replicates, sep = "/"),
    Unrun = performance$unrun_replicates,
    `Applicable/N.A.` = paste(performance$applicable_replicates, performance$not_applicable, sep = "/"),
    `Est. avail/miss` = paste(performance$n_estimates, performance$missing_estimates, sep = "/"),
    `CI avail/miss` = paste(performance$n_intervals, performance$missing_intervals, sep = "/"),
    `Covered/CI` = paste(performance$n_covered, performance$n_intervals, sep = "/"),
    `CI yield %` = sprintf("%.1f", performance$interval_yield_pct),
    `Covered/applicable %` = sprintf("%.1f", performance$covered_per_applicable_pct),
    `GPS balance failures` = performance$design_failures,
    `Raw GPS avail` = performance$n_diagnostic,
    `Raw GPS bias` = sprintf("%.4f", performance$diagnostic_bias),
    `Raw GPS RMSE` = sprintf("%.4f", performance$diagnostic_rmse),
    `Fit errors` = performance$fit_errors,
    check.names = FALSE
  )
  columns <- Map(function(label, values) format(c(label, values), justify = "left"),
                 names(table), table)
  lines <- do.call(paste, c(unname(columns), sep = "  "))
  c(
    "PM2.5 simulation performance",
    paste("Completed scenario-replicates", checkpoint_count),
    "",
    lines[1], strrep("-", nchar(lines[1])), lines[-1],
    "",
    "theta = log(mu(7.7)/mu(5.9)); delta = log(mu(6.8)) - {log(mu(5.9))+log(mu(7.7))}/2.",
    "mu(a) = E{Y_i(a)/N_i}, with the same dose assigned to every area and no interference.",
    "Parentheses contain Monte Carlo standard errors. Coverage uses nominal 95% intervals in independent scenarios.",
    "Coverage MCSE is in percentage points (pp). Counts show available/missing among applicable completed replicates.",
    "Not-applicable methods are counted separately and excluded from fit failures, missing estimates, and interval denominators.",
    "Exact zero classical proxy-error variance is outside the interior Gaussian reference-prior MI model; MI is not attempted at that boundary.",
    "Coverage uses available intervals. CI yield and covered/applicable use completed replicates eligible for coverage; covered/applicable is not conditional coverage.",
    "Empirical SD uses available point estimates; mean SE uses available intervals. Their counts may differ.",
    "GPS primary estimates require accepted designs. Their bias/RMSE can be conditional on acceptance; inspect the failure counts.",
    "Raw GPS diagnostic metrics retain all finite best-candidate estimates, including unaccepted designs; they are not validated causal estimates.",
    "GPS bootstrap variance uses all finite raw refits, not just balanced refits. Primary intervals additionally require sufficient balanced refits.",
    "Spatial scenarios model correlated proxy error only; spatial coverage is not evaluated by iid interval procedures.",
    "An asterisk marks metrics conditional on successful estimation or interval calculation.",
    "paired_comparisons.csv reports method_b MSE minus method_a MSE on jointly available replicates, with its paired MCSE.",
    "Paired comparisons retain completed, applicable, available, and accepted-design counts; primary and raw GPS comparisons are separate."
  )
}

# Append the design information from the same frozen scenario registry used
# for execution. Matching preserves table order and never expands a result.
add_scenario_metadata <- function(table, scenario_catalog) {
  if (is.null(table) || !nrow(table) || is.null(scenario_catalog)) return(table)
  id_column <- if ("name" %in% names(scenario_catalog)) "name" else "scenario"
  if (!id_column %in% names(scenario_catalog) ||
      anyDuplicated(scenario_catalog[[id_column]]))
    stop("Scenario metadata must have a unique name or scenario column.")
  index <- match(table$scenario, scenario_catalog[[id_column]])
  if (anyNA(index)) stop("Results contain a scenario absent from the frozen registry.")
  columns <- setdiff(names(scenario_catalog), c(id_column, names(table)))
  metadata <- scenario_catalog[index, columns, drop = FALSE]
  rownames(metadata) <- NULL
  cbind(table, metadata)
}

# Compare squared errors within a replicate rather than subtracting two
# independent summary MCSEs. Positive differences mean method_b has larger
# MSE. GPS primary estimates and raw best-candidate diagnostics answer
# different questions and are therefore kept in separate rows.
summarize_paired <- function(estimates, planned = NULL, scenario_catalog = NULL) {
  if (is.null(estimates) || !nrow(estimates)) return(data.frame())
  required <- c("scenario", "replicate", "method", "contrast", "estimate", "truth")
  if (!all(required %in% names(estimates))) stop("Incomplete estimate table for paired comparisons.")
  key <- estimates[c("scenario", "replicate", "method", "contrast")]
  if (anyDuplicated(key)) stop("Duplicate scenario/replicate/method/contrast rows.")
  if (!"applicable" %in% names(estimates)) estimates$applicable <- TRUE
  if (!"design_failed" %in% names(estimates)) estimates$design_failed <- NA
  if (!"diagnostic_estimate" %in% names(estimates)) estimates$diagnostic_estimate <- NA_real_
  if (!"error" %in% names(estimates)) estimates$error <- ""
  comparisons <- rbind(
    c("Naive-GPS", "Oracle-GPS"), c("Naive-GPS", "RC-GPS"),
    c("RC-GPS", "Oracle-GPS"),
    c("Naive-BART", "Oracle-BART"), c("Naive-BART", "MI-BART"),
    c("MI-BART", "Oracle-BART"),
    c("RC-GPS", "RC-GPS+quadratic"), c("MI-BART", "MI-BART+quadratic")
  )
  groups <- split(estimates, interaction(estimates$scenario, estimates$contrast,
                                         drop = TRUE, lex.order = TRUE))
  output <- list()
  for (data in groups) {
    for (j in seq_len(nrow(comparisons))) {
      methods <- comparisons[j, ]
      if (!all(methods %in% data$method)) next
      columns <- c("replicate", "estimate", "truth", "applicable", "design_failed",
                   "diagnostic_estimate", "error")
      a <- data[data$method == methods[1], columns, drop = FALSE]
      b <- data[data$method == methods[2], columns, drop = FALSE]
      a$present <- b$present <- TRUE
      joined <- merge(a, b, by = "replicate", all = TRUE, suffixes = c("_a", "_b"), sort = TRUE)
      present_a <- joined$present_a %in% TRUE
      present_b <- joined$present_b %in% TRUE
      applicable_a <- present_a & joined$applicable_a %in% TRUE
      applicable_b <- present_b & joined$applicable_b %in% TRUE
      both_applicable <- applicable_a & applicable_b
      both_truth <- present_a & present_b & is.finite(joined$truth_a) & is.finite(joined$truth_b)
      if (any(abs(joined$truth_a[both_truth] - joined$truth_b[both_truth]) > 1e-12))
        stop("Paired methods do not have the same causal truth.")
      n_planned <- if (is.null(planned)) nrow(joined) else planned
      if (length(n_planned) != 1L || !is.finite(n_planned) || n_planned < nrow(joined))
        stop("Planned replicate count is smaller than the observed paired data.")
      versions <- if (all(grepl("GPS", methods, fixed = TRUE))) c("primary", "raw_gps_diagnostic") else "primary"
      for (version in versions) {
        prefix <- if (version == "primary") "estimate" else "diagnostic_estimate"
        value_a <- joined[[paste0(prefix, "_a")]]
        value_b <- joined[[paste0(prefix, "_b")]]
        available_a <- applicable_a & is.finite(value_a) & is.finite(joined$truth_a)
        available_b <- applicable_b & is.finite(value_b) & is.finite(joined$truth_b)
        joint <- available_a & available_b
        n_joint <- sum(joint)
        error_a <- value_a[joint] - joined$truth_a[joint]
        error_b <- value_b[joint] - joined$truth_b[joint]
        squared_difference <- error_b^2 - error_a^2
        bias_difference <- error_b - error_a
        output[[length(output) + 1L]] <- data.frame(
          scenario = data$scenario[1], contrast = data$contrast[1],
          method_a = methods[1], method_b = methods[2], estimate_type = version,
          planned_replicates = n_planned,
          completed_a = sum(present_a), completed_b = sum(present_b),
          unrun_a = n_planned - sum(present_a), unrun_b = n_planned - sum(present_b),
          applicable_a = sum(applicable_a), applicable_b = sum(applicable_b),
          not_applicable_a = sum(present_a & !applicable_a),
          not_applicable_b = sum(present_b & !applicable_b),
          available_a = sum(available_a), available_b = sum(available_b),
          jointly_applicable = sum(both_applicable), jointly_available = n_joint,
          jointly_missing = sum(both_applicable & !joint),
          conditional_on_joint_success = n_joint < sum(both_applicable),
          accepted_design_a = if (grepl("GPS", methods[1], fixed = TRUE))
            sum(applicable_a & joined$design_failed_a %in% FALSE) else NA_integer_,
          accepted_design_b = if (grepl("GPS", methods[2], fixed = TRUE))
            sum(applicable_b & joined$design_failed_b %in% FALSE) else NA_integer_,
          fit_errors_a = sum(applicable_a & !is.na(joined$error_a) & nzchar(joined$error_a)),
          fit_errors_b = sum(applicable_b & !is.na(joined$error_b) & nzchar(joined$error_b)),
          paired_bias_a = if (n_joint) mean(error_a) else NA_real_,
          paired_bias_b = if (n_joint) mean(error_b) else NA_real_,
          paired_mse_a = if (n_joint) mean(error_a^2) else NA_real_,
          paired_mse_b = if (n_joint) mean(error_b^2) else NA_real_,
          mse_b_minus_a = if (n_joint) mean(squared_difference) else NA_real_,
          mse_difference_mcse = if (n_joint > 1L) sd(squared_difference) / sqrt(n_joint) else NA_real_,
          bias_b_minus_a = if (n_joint) mean(bias_difference) else NA_real_,
          bias_difference_mcse = if (n_joint > 1L) sd(bias_difference) / sqrt(n_joint) else NA_real_,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(output)) return(data.frame())
  result <- do.call(rbind, output)
  rownames(result) <- NULL
  add_scenario_metadata(result, scenario_catalog)
}

