true_rates <- function(curved, evaluation = doses, outcome_quad = 0, effect_scale = 1) {
  # E exp(.2*C1+q*C1^2)=exp(.02/(1-2*q))/sqrt(1-2*q) and
  # E exp(.2*C2)=exp(.02), for independent standard normals.
  # This is E{Y_i(a) / N_i}, not an average of noisy simulated counts.
  if (length(outcome_quad) != 1L || !is.finite(outcome_quad) || outcome_quad >= 0.5)
    stop("outcome_quad must be finite and below 0.5 for a finite population mean.")
  0.01 * exp(exposure_effect(evaluation, curved, effect_scale) +
               0.02 / (1 - 2 * outcome_quad) + 0.02) / sqrt(1 - 2 * outcome_quad)
}

potential_rates <- function(data, evaluation, curved, outcome_quad = 0, effect_scale = 1) {
  baseline <- 0.01 * exp(0.2 * (data$C1 + data$C2) + outcome_quad * data$C1^2)
  outer(baseline, exp(exposure_effect(evaluation, curved, effect_scale)))
}

rng_substream <- function(stream, index = 0L) {
  if (length(stream) != 7L || stream[1] %% 100L != 7L ||
      length(index) != 1L || !is.finite(index) || index < 0 || index != as.integer(index))
    stop("Expected a L'Ecuyer-CMRG stream and a nonnegative integer substream index.")
  for (i in seq_len(index)) stream <- parallel::nextRNGSubStream(stream)
  stream
}

generate_data <- function(s, spatial = NULL, stream = NULL) {
  if (nrow(s) != 1L) stop("generate_data requires exactly one scenario row.")
  validate_scenarios(s)
  if (is.null(stream)) {
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      stop("Supply a replicate RNG stream to generate_data.")
    stream <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  stream <- rng_substream(stream)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  # Fixed component substreams prevent a change in n, validation fraction or
  # error mechanism from shifting subsequent random draws. The same replicate
  # stream is used across scenarios. Substreams 0..6 are reserved for the DGP;
  # the estimator driver uses 100+ for bootstrap and fitting randomness.
  draw <- function(index, f) {
    assign(".Random.seed", rng_substream(stream, index), envir = .GlobalEnv)
    f()
  }
  n <- s$n
  C1 <- draw(0L, function() rnorm(n))
  C2 <- draw(1L, function() rnorm(n))
  C3 <- draw(2L, function() rnorm(n))
  z_a <- draw(3L, function() rnorm(n))
  z_w <- draw(4L, function() rnorm(n))
  U_Y <- draw(5L, function() runif(n))
  validation_priority <- draw(6L, function() runif(n))
  V <- seq_len(n) %in% order(validation_priority)[seq_len(round(n * s$validation_fraction))]
  mean_a <- 7 + (0.8 * s$exposure_conf_scale) * C1 + (0.4 * s$exposure_conf_scale) * C2
  shift <- s$kappa * (0.1 * C1 + 0.3 * C2) + s$proxy_c3 * C3 + s$q * C1^2

  if (s$berkson) {
    # Berkson reliability is Var(W-shift|C)/Var(A|C), which also equals
    # Corr(A,W|C)^2. Keep Var(A)=1.8 while splitting its residual variance.
    # The forward Gaussian form is W|A,C with slope lambda and residual
    # variance lambda*(1-lambda)*sigma_A^2. This is not the classical
    # absolute error variance at the same lambda.
    W <- mean_a + shift + sqrt(s$reliability) * s$exposure_resid_sd * z_w
    A <- W - shift + s$error_sd * z_a
  } else {
    A <- mean_a + s$exposure_resid_sd * z_a
    if (s$spatial) {
      if (is.null(spatial$T) || length(dim(spatial$T)) != 2L || any(dim(spatial$T) != c(n, n)) ||
          any(!is.finite(spatial$T))) stop("The scenario requires a validated spatial object of size n by n.")
      z_w <- drop(spatial$T %*% z_w)
    }
    error_sd <- s$error_sd * exp((s$gamma * C3 - s$gamma^2 / 2) / 2)
    W <- A + shift + error_sd * z_w
  }
  N <- rep(10000, n)
  rate <- 0.01 * exp(exposure_effect(A, s$curved, s$effect_scale) +
                     0.2 * (C1 + C2) + s$outcome_quad * C1^2)
  # An explicit structural outcome model: one U_Y per area defines both
  # the factual count and all potential counts. Each marginal is Poisson,
  # and evaluating the potential-outcome function at A reproduces Y.
  # No other area's exposure enters this model (no interference).
  Y <- qpois(U_Y, N * rate)

  # Keep the full truth separate. Only the oracle fits receive this vector.
  observed <- data.frame(id = seq_len(n), C1, C2, C3, W, Y, N, R = Y / N, V,
                         A_valid = ifelse(V, A, NA_real_))
  mean_potential_rate <- potential_rates(observed, doses, s$curved,
                                         s$outcome_quad, s$effect_scale)
  mean_potential_count <- mean_potential_rate * N
  potential_count <- matrix(qpois(rep(U_Y, length(doses)), mean_potential_count), nrow = n)
  potential <- data.frame(
    id = rep(seq_len(n), length(doses)), dose = rep(doses, each = n),
    exposure_role = rep(c("control", "middle", "treated"), each = n),
    mean_rate = as.vector(mean_potential_rate),
    mean_count = as.vector(mean_potential_count), Y_potential = as.vector(potential_count)
  )
  truth_rates <- data.frame(dose = doses, exposure_role = c("control", "middle", "treated"),
                            population_rate = true_rates(s$curved, outcome_quad = s$outcome_quad,
                                                         effect_scale = s$effect_scale),
                            finite_sample_rate = colMeans(mean_potential_rate),
                            realized_potential_rate = colMeans(potential_count / N))
  # Truth is deliberately separate from the estimator-facing observed data.
  list(observed = observed, A = A, potential_outcomes = potential, truth_rates = truth_rates,
       generated_data = cbind(observed, A_true = A, factual_mean_rate = rate, U_Y = U_Y))
}

proxy_covariates <- function(data, quadratic = FALSE) {
  D <- cbind(intercept = 1, C1 = data$C1, C2 = data$C2, C3 = data$C3)
  if (quadratic) D <- cbind(D, C1_squared = data$C1^2)
  D
}

calibrate_ols <- function(data, quadratic = FALSE) {
  design <- cbind(W = data$W, proxy_covariates(data, quadratic))
  valid <- data$V
  if (sum(valid) <= ncol(design)) return(rep(NA_real_, nrow(data)))
  fit <- lm.fit(design[valid, , drop = FALSE], data$A_valid[valid])
  if (fit$rank < ncol(design)) return(rep(NA_real_, nrow(data)))
  drop(design %*% fit$coefficients)
}

prepare_spatial <- function(centroids, n = 1000L) {
  # Input coordinates are longitude and latitude in decimal degrees. Use
  # great-circle distances in km, keeping the CSV row order for the area IDs.
  coords <- c("longitude", "latitude")
  if (nrow(centroids) != n || !all(coords %in% names(centroids)) ||
      !all(vapply(centroids[coords], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(centroids[coords]))) ||
      any(abs(centroids$longitude) > 180) || any(abs(centroids$latitude) > 90) ||
      anyDuplicated(centroids[coords])) {
    stop(sprintf("Expected %d distinct centroids with longitude and latitude in degrees.", n))
  }
  lon <- centroids$longitude * pi / 180
  lat <- centroids$latitude * pi / 180
  a <- sin(outer(lat, lat, "-") / 2)^2 +
    outer(cos(lat), cos(lat)) * sin(outer(lon, lon, "-") / 2)^2
  distance <- 2 * 6371.0088 * asin(sqrt(pmin(a, 1)))
  diag(distance) <- Inf
  bands <- list(distance <= 10, distance > 10 & distance <= 20,
                distance > 20 & distance <= 40)
  counts <- vapply(bands, rowSums, numeric(n))
  complete <- rowSums(counts > 0) == 3L
  M <- diag(n)
  weights <- c(0.873326, 0.033130, 0.046112)
  for (j in seq_along(bands)) {
    # If any band is empty, this area receives none of the three adjustments.
    M <- M + weights[j] * bands[[j]] * (complete / pmax(1, counts[, j]))
  }
  T <- M / sqrt(rowSums(M^2))
  K <- tcrossprod(T)
  if (!any(abs(K[upper.tri(K)]) > 1e-12)) {
    stop("The centroids produce no spatial correlation under the three-band rule.")
  }
  chol_K <- chol(K)
  list(T = T, K = K, precision = chol2inv(chol_K), lower = t(chol_K),
       adjusted_areas = sum(complete))
}

spatial_validation <- function(data, spatial) {
  # These matrices depend on the validation indices, so compute them once
  # per replicate and share them between spatial RC and MI.
  Q_rows <- spatial$precision[!data$V, , drop = FALSE]
  list(Q_rows = Q_rows, spectrum = eigen(Q_rows[, !data$V], symmetric = TRUE))
}

calibrate_spatial <- function(data, spatial, validation) {
  D <- proxy_covariates(data)
  V <- data$V
  n <- nrow(data)
  nv <- sum(V)
  p <- ncol(D)
  A_v <- data$A_valid[V]
  D_v <- D[V, , drop = FALSE]
  known_a <- ifelse(V, data$A_valid, 0)
  lambda <- validation$spectrum$values

  # Factor the observed likelihood as p(A_v) p(W | A_v). With
  # r = var(W | A,D) / var(A | D) denoting the variance scale ratio,
  # the conditional proxy covariance is var(A | D) * (r K + b^2 diag(!V)).
  # Whitening and rotating once reduces the trial GLS fits to O(n) rows.
  columns <- cbind(data$W, known_a, D, D * !V)
  rotated_v <- forwardsolve(t(chol(spatial$K[V, V])), columns[V, , drop = FALSE])
  rotated_m <- crossprod(validation$spectrum$vectors, validation$Q_rows %*% columns) /
    sqrt(lambda)
  rotated <- rbind(rotated_v, rotated_m)
  proxy_cols <- 2L + seq_len(p)
  exposure_cols <- 2L + p + seq_len(p)
  validation_design <- cbind(matrix(0, nv, p), D_v)

  profile <- function(par, return_fit = FALSE) {
    b <- par[1]
    r <- exp(par[2])
    scale <- c(rep(r, nv), r + b^2 * lambda)
    response <- (rotated[, 1] - b * rotated[, 2]) / sqrt(scale)
    design <- cbind(rotated[, proxy_cols], b * rotated[, exposure_cols]) / sqrt(scale)
    fit <- lm.fit(rbind(design, validation_design), c(response, A_v))
    var_a <- mean(fit$residuals^2)
    if (return_fit) return(list(beta = fit$coefficients, var_a = var_a, var_w = r * var_a))
    (n + nv) * log(var_a) + sum(log(scale))
  }

  start_a <- lm.fit(D_v, A_v)
  start_w <- lm.fit(cbind(A_v, D_v), data$W[V])
  start_ratio <- mean(start_w$residuals^2) / mean(start_a$residuals^2)
  opt <- nlminb(c(start_w$coefficients[1], log(start_ratio)), profile,
                lower = c(-Inf, -20), upper = c(Inf, 20))
  if (opt$convergence != 0L) stop("Spatial calibration likelihood did not converge.")
  fit <- profile(opt$par, return_fit = TRUE)
  b <- opt$par[1]
  mean_a <- drop(D %*% fit$beta[p + seq_len(p)])
  mean_w <- drop(D %*% fit$beta[seq_len(p)]) + b * mean_a

  # Predict E(A | W,D) for all areas. The validation values enter the fit.
  cov_w <- fit$var_w * spatial$K
  diag(cov_w) <- diag(cov_w) + b^2 * fit$var_a
  upper <- chol(cov_w)
  mean_a + b * fit$var_a * drop(backsolve(upper, forwardsolve(t(upper), data$W - mean_w)))
}
