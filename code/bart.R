new_bart <- function(data, x, settings, draws = 1L, thin = 1L) {
  # Fix the split grid at initialization. For MI this uses the initial
  # calibration draw and stays fixed when the latent exposures move.
  if (length(thin) != 1L || !is.finite(thin) || thin < 1L || thin != as.integer(thin))
    stop("BART thinning must be a positive integer.")
  cut_rule <- settings$bart_cut_rule
  if (is.null(cut_rule)) cut_rule <- "quantile"
  if (!cut_rule %in% c("quantile", "uniform")) stop("Unknown BART cutpoint rule.")
  predictors <- cbind(X = x, C1 = data$C1, C2 = data$C2)
  weights <- data$N / mean(data$N)
  control <- dbarts::dbartsControl(
    n.trees = settings$bart_trees, n.cuts = settings$bart_cuts,
    n.chains = 1L, n.threads = 1L, n.samples = draws, n.thin = as.integer(thin),
    keepTrees = FALSE, updateState = FALSE, verbose = FALSE
  )
  # Match the author's dbarts default: sigma is estimated from residuals.
  # Supplying sd(R) also recalibrates the residual-variance PRIOR; it is not
  # merely an initialization, and includes variation explained by covariates.
  sampler <- dbarts::dbarts(predictors, data$R, weights = weights, control = control,
                           n.samples = draws)
  if (cut_rule == "quantile") {
    probs <- seq_len(settings$bart_cuts) / (settings$bart_cuts + 1)
    cuts <- unique(as.numeric(quantile(x, probs, names = FALSE)))
    sampler$setCutPoints(cuts, column = 1L)
  } else {
    # With updateState=FALSE the cached state starts NULL. Explicitly store
    # it before reading the actual default grid used by dbarts.
    sampler$storeState()
    cuts <- attr(sampler$state, "cutPoints")[[1L]]
    if (!length(cuts) || any(!is.finite(cuts)))
      stop("The uniform BART exposure cutpoint grid is unavailable.")
  }
  if (draws > 1L) {
    control@keepTrees <- TRUE
    sampler$setControl(control)
  }
  list(sampler = sampler, cuts = cuts, weights = weights)
}

bart_curve <- function(data, x, fitted, model, settings, intervals) {
  # Each tree is constant in exposure between its split points. One actual
  # exposure per occupied interval gives the exact empirical standardization
  # over all confounder rows, using n * (cuts + 1) predictions at most.
  bins <- findInterval(x, model$cuts, left.open = TRUE)
  group <- match(bins, unique(bins))
  representatives <- x[match(seq_len(max(group)), group)]
  marginal <- vapply(representatives, function(a) {
    prediction <- model$sampler$predict(cbind(X = a, C1 = data$C1, C2 = data$C2))
    if (is.null(dim(prediction))) prediction else rowMeans(prediction)
  }, numeric(length(x)))
  mean_at_x <- colMeans(marginal)
  pseudo <- data$R - fitted + mean_at_x[group]
  rates <- rep(NA_real_, length(doses))
  contribution <- matrix(NA_real_, length(x), length(doses))
  if (intervals) centered <- sweep(marginal, 2L, mean_at_x, "-")
  for (j in seq_along(doses)) {
    smooth <- local_linear(x, pseudo, doses[j], bart_bandwidth(settings, length(x)), model$weights)
    rates[j] <- smooth$rate
    if (intervals && is.finite(smooth$rate)) {
      # Josey et al. Supplement S2, Eq. (6). The first term uses the
      # local-linear residual. The second integrates the centered outcome
      # predictions over the empirical exposure distribution.
      group_weight <- rowsum(smooth$leverage, group)
      contribution[, j] <- smooth$leverage * smooth$residuals +
        drop(centered %*% group_weight) / length(x)
    }
  }
  covariance <- if (intervals) crossprod(contribution) else NULL
  list(rates = rates, contrasts = log_contrasts(rates, covariance))
}

bart_analysis <- function(data, x, settings, intervals) {
  thin <- settings$bart_thin
  if (is.null(thin)) thin <- 1L
  if (length(thin) != 1L || !is.finite(thin) || thin < 1L ||
      thin != as.integer(thin) || settings$bart_burn %% thin != 0L)
    stop("BART burn-in sweeps must be divisible by positive integer bart_thin.")
  model <- new_bart(data, x, settings, settings$bart_draws, thin = thin)
  # Low-level dbarts run() counts thinned batches, unlike bart()'s nskip.
  fit <- model$sampler$run(as.integer(settings$bart_burn / thin), settings$bart_draws)
  # Curves and sandwich variances are formed for each retained
  # posterior draw and pooled with Rubin's rules, exactly as in MI-BART. A
  # single posterior-mean fit would treat the outcome surface as known and
  # understate the variance (Oracle-BART SE/SD of 0.73-0.94 in test runs).
  bart_curve_pooled(data, x, fit$train, model, settings, intervals)
}

# Bandwidth for the BART local-linear smoother (same for Naive, Oracle and MI-BART).
bart_bandwidth <- function(settings, n) {
  h <- settings$bart_bandwidth
  if (is.null(h)) h <- settings$bandwidth
  if (!is.null(settings$bart_bandwidth_n_exponent)) h <- h * (n / 1000)^settings$bart_bandwidth_n_exponent
  h
}

bart_curve_pooled <- function(data, x, train, model, settings, intervals) {
  n <- length(x)
  train <- as.matrix(train)
  D <- ncol(train)
  bins <- findInterval(x, model$cuts, left.open = TRUE)
  group <- match(bins, unique(bins))
  representatives <- x[match(seq_len(max(group)), group)]
  # n x D predictions at each representative exposure; trees are constant
  # between split points, so this reproduces the full standardization.
  predictions <- lapply(representatives, function(a) {
    p <- model$sampler$predict(cbind(X = a, C1 = data$C1, C2 = data$C2))
    if (is.null(dim(p))) matrix(p, ncol = 1L) else p
  })
  if (any(vapply(predictions, ncol, 1L) != D))
    stop("Posterior predictions and training fits have different numbers of draws.")
  h <- bart_bandwidth(settings, n)
  estimates <- within <- matrix(NA_real_, nrow(contrast_weights), D)
  rates <- matrix(NA_real_, length(doses), D)
  for (d in seq_len(D)) {
    marginal <- vapply(predictions, function(p) p[, d], numeric(n))
    mean_at_x <- colMeans(marginal)
    pseudo <- data$R - train[, d] + mean_at_x[group]
    contribution <- matrix(NA_real_, n, length(doses))
    centered <- if (intervals) sweep(marginal, 2L, mean_at_x, "-")
    for (j in seq_along(doses)) {
      smooth <- local_linear(x, pseudo, doses[j], h, model$weights)
      rates[j, d] <- smooth$rate
      if (intervals && is.finite(smooth$rate)) {
        group_weight <- rowsum(smooth$leverage, group)
        contribution[, j] <- smooth$leverage * smooth$residuals + drop(centered %*% group_weight) / n
      }
    }
    contrasts <- log_contrasts(rates[, d], if (intervals) crossprod(contribution) else NULL)
    estimates[, d] <- contrasts$estimate
    within[, d] <- contrasts$variance
  }
  result <- data.frame(contrast = rownames(contrast_weights), estimate = NA_real_, variance = NA_real_)
  critical <- rep(qnorm(0.975), nrow(result))
  for (j in which(rowSums(is.finite(estimates)) == D)) {
    result$estimate[j] <- mean(estimates[j, ])
    if (intervals && all(is.finite(within[j, ]))) {
      u <- mean(within[j, ])
      between <- (1 + 1 / D) * var(estimates[j, ])
      result$variance[j] <- u + between
      if (between > 0) critical[j] <- qt(0.975, df = (D - 1) * (1 + u / between)^2)
    }
  }
  list(rates = rowMeans(rates), contrasts = add_intervals(result, critical))
}

draw_normal_regression <- function(design, response) {
  # Conjugate Gaussian regression with reference prior p(beta, v) ~ 1 / v.
  fit <- lm.fit(design, response)
  p <- ncol(design)
  if (fit$rank < p) stop("A Gaussian submodel has a rank-deficient design.")
  variance <- sum(fit$residuals^2) / rchisq(1L, length(response) - p)
  beta <- fit$coefficients + sqrt(variance) * backsolve(chol(crossprod(design)), rnorm(p))
  list(beta = beta, variance = variance)
}

trace_diagnostics <- function(trace) {
  # Single-chain autocorrelation diagnostics are not a convergence test.
  # R-hat requires independent chains and is deliberately not invented here.
  columns <- setdiff(names(trace), "iteration")
  do.call(rbind, lapply(columns, function(name) {
    x <- trace[[name]]
    n <- length(x)
    ess <- lag1 <- mcse <- NA_real_
    status <- if (all(is.finite(x))) "too_few_draws" else "nonfinite_trace"
    if (n >= 4L && all(is.finite(x))) {
      if (sd(x) == 0) {
        status <- "constant_trace"
      } else {
        rho <- as.vector(acf(x, plot = FALSE, lag.max = n - 1L)$acf)[-1L]
        lag1 <- rho[1]
        pairs <- rho[seq.int(1L, length(rho) - 1L, by = 2L)] +
          rho[seq.int(2L, length(rho), by = 2L)]
        positive <- if (any(pairs <= 0)) seq_len(which(pairs <= 0)[1] - 1L) else seq_along(pairs)
        ess <- n / max(1, 1 + 2 * sum(pairs[positive]))
        mcse <- sd(x) / sqrt(ess)
        status <- "single_chain_only"
      }
    }
    data.frame(parameter = name, draws = n, effective_draws = ess,
               lag1 = lag1, mcse_mean = mcse, rhat = NA_real_, status = status)
  }))
}

propose_spatial <- function(x, missing, mean_a, proxy_residual, b, var_a, var_w, spatial) {
  # Given W and validated A, the Gaussian precision for missing A is
  # P = I / var_a + b^2 * Q_mm / var_w, where Q = solve(K).
  # Introduce u | A ~ N((dI-P) A, dI-P) with d > max(eigen(P)).
  # Given u, the missing values have independent Gaussian proposals
  # with precision d. The outcome MH step then factors by area.
  spectrum <- spatial$spectrum
  q_max <- max(spectrum$values) * (1 + 1e-6)
  d <- 1 / var_a + b^2 * q_max / var_w
  noise <- drop(spectrum$vectors %*%
                  (sqrt(q_max - spectrum$values) * rnorm(length(missing))))
  score <- (mean_a[missing] - x[missing]) / var_a +
    b / var_w * drop(spatial$Q_rows %*% proxy_residual)
  mean <- x[missing] + (score + abs(b) / sqrt(var_w) * noise) / d
  rnorm(length(missing), mean, 1 / sqrt(d))
}

mi_bart <- function(data, settings, intervals, quadratic = FALSE,
                    spatial = NULL, validation = NULL) {
  missing <- which(!data$V)
  C <- cbind(intercept = 1, C1 = data$C1, C2 = data$C2)
  D <- proxy_covariates(data, quadratic)
  x <- calibrate_ols(data, quadratic)
  x[missing] <- x[missing] + rnorm(length(missing), sd = sd(data$A_valid[data$V] - x[data$V]))
  x[data$V] <- data$A_valid[data$V]
  model <- new_bart(data, x, settings)
  sampler <- model$sampler

  # Whiten the proxy regression once for each fixed column in the spatial case.
  if (is.null(spatial)) {
    proxy_y <- data$W
    proxy_d <- D
  } else {
    proxy_y <- forwardsolve(spatial$lower, data$W)
    proxy_d <- forwardsolve(spatial$lower, D)
  }
  L <- settings$mi_draws
  saved <- vector("list", L)
  trace <- vector("list", L)
  accepted_since_draw <- 0L
  for (iteration in seq_len(settings$mi_burn + L * settings$mi_thin)) {
    exposure_fit <- draw_normal_regression(C, x)
    proxy_x <- if (is.null(spatial)) x else forwardsolve(spatial$lower, x)
    proxy_fit <- draw_normal_regression(cbind(proxy_x, proxy_d), proxy_y)
    mean_a <- drop(C %*% exposure_fit$beta)
    mean_w_given_a0 <- drop(D %*% proxy_fit$beta[-1L])
    b <- proxy_fit$beta[1]
    var_a <- exposure_fit$variance
    var_w <- proxy_fit$variance
    outcome <- sampler$run(0L, 1L)
    fitted <- drop(outcome$train)
    candidate <- x

    # Propose from the exposure/proxy part of the conditional. Only the
    # outcome likelihood remains in the Metropolis acceptance ratio.
    if (is.null(spatial)) {
      precision <- 1 / var_a + b^2 / var_w
      mean <- (mean_a / var_a + b / var_w * (data$W - mean_w_given_a0)) / precision
      candidate[missing] <- rnorm(length(missing), mean[missing], 1 / sqrt(precision))
    } else {
      residual <- data$W - mean_w_given_a0 - b * x
      candidate[missing] <- propose_spatial(x, missing, mean_a, residual, b, var_a, var_w, validation)
    }
    proposal_fit <- sampler$predict(cbind(X = candidate[missing],
                                         C1 = data$C1[missing], C2 = data$C2[missing]))
    y <- data$R[missing]
    log_ratio <- -0.5 * model$weights[missing] / outcome$sigma^2 *
      ((y - proposal_fit)^2 - (y - fitted[missing])^2)
    accept <- log(runif(length(missing))) < log_ratio
    accepted <- missing[accept]
    # Partial updates reject individual moves that would empty a BART leaf.
    # No tree is changed by the exposure update, and validated A stays fixed.
    next_x <- x
    next_x[accepted] <- candidate[accepted]
    installed <- sampler$setPredictor(next_x, column = 1L, forceUpdate = "partial")
    moved <- accepted[installed[accepted]]
    x[moved] <- candidate[moved]
    fitted[moved] <- proposal_fit[accept][installed[accepted]]

    post_burn <- iteration - settings$mi_burn
    if (post_burn <= 0L) next
    accepted_since_draw <- accepted_since_draw + length(moved)
    if (post_burn %% settings$mi_thin != 0L) next
    j <- post_burn %/% settings$mi_thin
    saved[[j]] <- bart_curve(data, x, fitted, model, settings, intervals)
    trace[[j]] <- data.frame(iteration = iteration, acceptance = accepted_since_draw /
                               (length(missing) * settings$mi_thin),
                             mean_missing_a = mean(x[missing]), proxy_slope = b,
                             sd_a = sqrt(var_a), sd_w = sqrt(var_w),
                             outcome_sd = outcome$sigma,
                             exposure_intercept = exposure_fit$beta[1],
                             exposure_c1 = exposure_fit$beta[2], exposure_c2 = exposure_fit$beta[3],
                             theta = saved[[j]]$contrasts$estimate[1],
                             delta = saved[[j]]$contrasts$estimate[2],
                             theta_within_variance = saved[[j]]$contrasts$variance[1],
                             delta_within_variance = saved[[j]]$contrasts$variance[2])
    accepted_since_draw <- 0L
  }
  stopifnot(identical(x[data$V], data$A_valid[data$V]))

  estimates <- vapply(saved, function(z) z$contrasts$estimate, numeric(2))
  within <- vapply(saved, function(z) z$contrasts$variance, numeric(2))
  rates <- rowMeans(vapply(saved, function(z) z$rates, numeric(length(doses))))
  result <- data.frame(contrast = rownames(contrast_weights), estimate = NA_real_,
                       variance = NA_real_)
  valid_draws <- rowSums(is.finite(estimates))
  critical <- rep(qnorm(0.975), nrow(result))
  for (j in which(valid_draws == L)) {
    result$estimate[j] <- mean(estimates[j, ])
    if (intervals && all(is.finite(within[j, ]))) {
      u <- mean(within[j, ])
      between <- (1 + 1 / L) * var(estimates[j, ])
      result$variance[j] <- u + between
      if (between > 0) critical[j] <- qt(0.975, df = (L - 1) * (1 + u / between)^2)
    }
  }
  trace <- do.call(rbind, trace)
  list(contrasts = add_intervals(result, critical), rates = rates,
       usable_draws = valid_draws, mi = trace, mixing = trace_diagnostics(trace))
}
