# Invoked through the single entry point: Rscript run.R check.
# These check mathematical and software properties, not Monte Carlo coverage.
study_scientific_checks <- function() {
  passed <- character()
  check <- function(label, condition) {
    if (!isTRUE(condition)) stop("FAILED: ", label, call. = FALSE)
    passed <<- c(passed, label)
    cat("PASS ", label, "\n", sep = "")
  }
  set.seed(731113L, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  stream <- .Random.seed
  check("Registry contains 48 unique scenarios", nrow(scenarios) == 48L && !anyDuplicated(scenarios$name))
  core <- scenarios[scenarios$design_block == "core", ]
  check("Core is a complete 32-cell factorial", nrow(core) == 32L &&
          nrow(unique(core[c("curved", "exposure_conf_scale", "outcome_quad", "reliability", "spatial")])) == 32L)
  check("Core keeps marginal exposure variance at 1.8",
        max(abs(0.8 * core$exposure_conf_scale^2 + core$exposure_resid_sd^2 - 1.8)) < 1e-12)
  check("Core reliability agrees with the generating variances",
        max(abs(core$exposure_resid_sd^2 / (core$exposure_resid_sd^2 + core$error_sd^2) - core$reliability)) < 1e-12)
  for (q in c(0, 0.1)) {
    c1 <- integrate(function(z) exp(-(0.5 - q) * z^2 + 0.2 * z) / sqrt(2 * pi),
                    -Inf, Inf, rel.tol = 1e-11)$value
    c2 <- integrate(function(z) exp(-0.5 * z^2 + 0.2 * z) / sqrt(2 * pi),
                    -Inf, Inf, rel.tol = 1e-11)$value
    check(paste("Population truth agrees with numerical integration at qY", q),
          max(abs(true_rates(TRUE, outcome_quad = q) -
                    0.01 * exp(exposure_effect(doses, TRUE)) * c1 * c2)) < 1e-11)
  }
  check("Theta is 0.09 in both response shapes", all(vapply(c(FALSE, TRUE), function(shape)
    abs(log_contrasts(true_rates(shape))$estimate[1] - 0.09) < 1e-12, logical(1))))
  check("Delta identifies log-response curvature",
        abs(log_contrasts(true_rates(FALSE))$estimate[2]) < 1e-12 &&
          abs(log_contrasts(true_rates(TRUE))$estimate[2] + 0.0128) < 0.00005)
  anchor <- scenarios[scenarios$name == "core_linear_better_q0_r50_iid", ]
  d <- generate_data(anchor, stream = stream)
  x <- d$generated_data
  check("Factual outcomes equal the potential-outcome function at true exposure",
        identical(x$Y, qpois(x$U_Y, x$N * x$factual_mean_rate)))
  check("Saved potential outcomes use the factual structural uniforms",
        identical(d$potential_outcomes$Y_potential,
                  qpois(rep(x$U_Y, length(doses)), d$potential_outcomes$mean_count)))
  check("Expected and realized potential rates are stored separately",
        all(c("population_rate", "finite_sample_rate", "realized_potential_rate") %in% names(d$truth_rates)))
  check("Finite-sample and population contrasts agree for the separable DGP",
        max(abs(log_contrasts(d$truth_rates$population_rate)$estimate -
                  log_contrasts(d$truth_rates$finite_sample_rate)$estimate)) < 1e-12)
  check("Non-oracle inputs expose true A only in validation records",
        all(is.na(d$observed$A_valid[!d$observed$V])) &&
          !any(c("A_true", "Y_potential", "U_Y") %in% names(d$observed)))
  more <- generate_data(scenarios[scenarios$name == "sens_linear_validation30", ], stream = stream)
  same_columns <- c("C1", "C2", "C3", "W", "Y", "A_true", "U_Y")
  check("Changing validation fraction preserves the generated data and nests validation",
        identical(x[same_columns], more$generated_data[same_columns]) &&
          all(more$observed$V[d$observed$V]) && sum(more$observed$V) == 300L)
  larger <- generate_data(scenarios[scenarios$name == "sens_linear_n2000", ], stream = stream)
  check("Separate component streams preserve latent prefixes as n changes",
        identical(x[same_columns], larger$generated_data[seq_len(nrow(x)), same_columns]))
  # Unit tests use a constructed covariance, never substitute study geography.
  paired_spatial <- anchor
  paired_spatial$spatial <- TRUE
  K <- 0.2^abs(outer(seq_len(anchor$n), seq_len(anchor$n), "-"))
  spatial_data <- generate_data(paired_spatial, list(T = t(chol(K))), stream)
  factual_columns <- c("C1", "C2", "C3", "Y", "A_true", "U_Y", "V")
  check("Changing proxy correlation preserves true exposures and outcomes",
        identical(x[factual_columns], spatial_data$generated_data[factual_columns]) &&
          identical(d$potential_outcomes, spatial_data$potential_outcomes) &&
          !identical(x$W, spatial_data$generated_data$W))
  zero <- generate_data(scenarios[scenarios$name == "boundary_linear_zero_error", ], stream = stream)
  check("Zero-error boundary has exact W=A", identical(zero$observed$W, zero$A))
  check("A different replicate receives a different latent dataset",
        !identical(x$C1, generate_data(anchor, stream = parallel::nextRNGStream(stream))$observed$C1))
  check("Invalid variance cannot become a zero-width confidence interval",
        is.na(add_intervals(data.frame(estimate = 0, variance = -0.01))$lower))
  for (j in seq_len(25L)) {
    donor <- sort(round(rnorm(25L), 1))
    cost <- runif(25L)
    template <- rnorm(30L)
    picked <- nearest_donor(donor, cost, template)
    exact <- vapply(template, function(t) min(cost + abs(donor - t)), numeric(1))
    stopifnot(max(abs(cost[picked] + abs(donor[picked] - template) - exact)) < 1e-12)
  }
  check("Fast GPS donor search agrees with exhaustive matching", TRUE)
  # Independently reconstruct the BART standardization and stacked influence
  # covariance using all n^2 predictions rather than the compressed algorithm.
  n <- 70L
  test_data <- data.frame(C1 = rnorm(n), C2 = rnorm(n), R = rnorm(n, 0.03, 0.002), N = 10000)
  exposure <- sample(seq(4.7, 8.9, length.out = n))
  cuts <- c(5.2, 5.9, 6.3, 6.8, 7.4, 7.7, 8.1)
  prediction <- function(newdata) 0.02 + 0.0004 * findInterval(newdata[, "X"], cuts, left.open = TRUE) +
    0.001 * newdata[, "C1"] + 0.0005 * newdata[, "C2"]^2
  model <- list(cuts = cuts, weights = rep(1, n), sampler = list(predict = prediction))
  fitted <- prediction(cbind(X = exposure, C1 = test_data$C1, C2 = test_data$C2))
  settings <- simulation_settings("pilot")
  compressed <- bart_curve(test_data, exposure, fitted, model, settings, TRUE)
  marginal <- vapply(exposure, function(a) prediction(cbind(X = a, C1 = test_data$C1, C2 = test_data$C2)), numeric(n))
  average <- colMeans(marginal)
  centered <- sweep(marginal, 2L, average, "-")
  pseudo <- test_data$R - fitted + average
  direct_rates <- numeric(3L)
  contribution <- matrix(0, n, 3L)
  for (j in seq_along(doses)) {
    fit <- local_linear(exposure, pseudo, doses[j], bart_bandwidth(settings, n), rep(1, n))
    direct_rates[j] <- fit$rate
    contribution[, j] <- fit$leverage * fit$residuals + as.vector(centered %*% fit$leverage) / n
  }
  direct <- log_contrasts(direct_rates, crossprod(contribution))
  check("Compressed BART rates and joint covariance agree with direct calculation",
        max(abs(compressed$rates - direct_rates)) < 1e-12 &&
          max(abs(compressed$contrasts$variance - direct$variance)) < 1e-12)
  # Per-draw pooling (Rubin) must equal a direct draw-by-draw calculation.
  draw_shift <- function(newdata, d) prediction(newdata) + 0.0002 * d * newdata[, "C1"]
  draw_predict <- function(newdata) vapply(1:3, function(d) draw_shift(newdata, d), numeric(nrow(newdata)))
  draw_train <- draw_predict(cbind(X = exposure, C1 = test_data$C1, C2 = test_data$C2))
  pooled_model <- list(cuts = cuts, weights = rep(1, n), sampler = list(predict = draw_predict))
  pooled <- bart_curve_pooled(test_data, exposure, draw_train, pooled_model, settings, TRUE)
  est_d <- within_d <- matrix(NA_real_, 2L, 3L)
  for (d in 1:3) {
    marginal_d <- vapply(exposure, function(a) draw_shift(cbind(X = a, C1 = test_data$C1, C2 = test_data$C2), d), numeric(n))
    average_d <- colMeans(marginal_d); centered_d <- sweep(marginal_d, 2L, average_d, "-")
    pseudo_d <- test_data$R - draw_train[, d] + average_d
    rates_d <- numeric(3L); contribution_d <- matrix(0, n, 3L)
    for (j in seq_along(doses)) {
      fit <- local_linear(exposure, pseudo_d, doses[j], bart_bandwidth(settings, n), rep(1, n))
      rates_d[j] <- fit$rate
      contribution_d[, j] <- fit$leverage * fit$residuals + as.vector(centered_d %*% fit$leverage) / n
    }
    lc <- log_contrasts(rates_d, crossprod(contribution_d)); est_d[, d] <- lc$estimate; within_d[, d] <- lc$variance
  }
  pooled_direct <- rowMeans(within_d) + (1 + 1 / 3) * apply(est_d, 1, var)
  check("Pooled BART estimate and Rubin variance agree with direct draw-by-draw calculation",
        max(abs(pooled$contrasts$estimate - rowMeans(est_d))) < 1e-12 &&
          max(abs(pooled$contrasts$variance - pooled_direct)) < 1e-12)
  # A fixed-tuning GPS refit reproduces the searched design it was fixed from.
  gps_check_settings <- simulation_settings("pilot")
  gps_check_x <- 7 + 0.8 * test_data$C1 + 0.4 * test_data$C2 + rnorm(n)
  gps_check_data <- data.frame(id = seq_len(n), C1 = test_data$C1, C2 = test_data$C2)
  searched <- gps_design(gps_check_data, gps_check_x, gps_check_settings, FALSE)
  check("Fixed-tuning search produced a selected design", !is.null(searched$selected))
  refit <- gps_design(gps_check_data, gps_check_x, gps_check_settings, FALSE,
                      fixed = as.list(searched$selected[c("trees", "caliper", "gps_weight")]))
  check("Fixed-tuning GPS design reproduces the searched design", identical(searched$reuse, refit$reuse))
  check("Bootstrap resample size is floor(4 sqrt(n)) with fixed tuning and no balance gate by default",
        floor(simulation_settings("production")$boot_m_multiplier * sqrt(1000)) == 126 &&
          floor(simulation_settings("production")$boot_m_multiplier * sqrt(500)) == 89 &&
          isTRUE(simulation_settings("production")$boot_fixed_tuning) &&
          !isTRUE(simulation_settings("production")$boot_require_balance))
  summary_fixture <- data.frame(scenario = "check", method = "GPS", contrast = "theta", truth = 0,
    coverage_evaluated = TRUE, estimate = c(0, 1, 2, 3), se = c(0.1, NA, NA, NA),
    lower = c(-0.2, NA, NA, NA), upper = c(0.2, NA, NA, NA), elapsed_seconds = 1, error = "")
  summary <- summarize_group(summary_fixture, 4L)
  check("Coverage denominator distinguishes available intervals from all completed replicates",
        summary$coverage_pct == 100 && summary$n_intervals == 1 &&
          summary$interval_yield_pct == 25 && summary$covered_per_completed_pct == 25 &&
          summary$ci_subset_bias == 0 && summary$bias == 1.5)
  cat(length(passed), "scientific/software checks passed. These do not establish nominal coverage.\n")
  invisible(passed)
}
