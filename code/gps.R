# Exact L1 matching in one sorted GPS coordinate. On either side of a
# template GPS, distance is linear in GPS. A running minimum of the donor
# cost on each side avoids an n-by-n distance matrix at each dose.
nearest_donor <- function(donor_gps, exposure_cost, template_gps) {
  running_best <- function(cost) {
    cummax(ifelse(cost == cummin(cost), seq_along(cost), 1L))
  }
  left_cost <- exposure_cost - donor_gps
  right_cost <- exposure_cost + donor_gps
  left <- running_best(left_cost)
  k <- length(donor_gps)
  right <- k + 1L - rev(running_best(rev(right_cost)))
  split <- findInterval(template_gps, donor_gps)
  left_distance <- c(Inf, left_cost[left])[split + 1L] + template_gps
  right_distance <- c(right_cost[right], Inf)[split + 1L] - template_gps
  ifelse(left_distance <= right_distance, c(NA_integer_, left)[split + 1L],
         c(right, NA_integer_)[split + 1L])
}

gps_matches <- function(x, gps, target, donor_order, a, caliper, gps_weight,
                        x_span, covariates, area_id, min_ess, diagnose) {
  candidates <- donor_order[abs(x[donor_order] - a) <= caliper]
  n <- length(x)
  donors <- integer()
  if (length(candidates)) {
    cost <- (1 - gps_weight) * abs(x[candidates] - a) / x_span
    picked <- nearest_donor(gps_weight * gps[candidates], cost, gps_weight * target)
    donors <- candidates[picked]
  }
  count <- tabulate(donors, nbins = n)
  if (!diagnose) return(list(count = count))

  n_matched <- length(donors)
  ess <- max_reuse <- 0
  unique_donors <- 0L
  outside <- 1
  smd <- rep(NA_real_, ncol(covariates))
  if (n_matched) {
    # Bootstrap copies of a donor count as one source area for diagnostics.
    reuse <- tabulate(area_id[donors])
    unique_donors <- sum(reuse > 0)
    max_reuse <- max(reuse)
    ess <- n_matched^2 / sum(reuse^2)
    outside <- mean(target < min(gps[candidates]) | target > max(gps[candidates]))
    smd <- unname(colMeans(covariates[donors, , drop = FALSE]))
  }
  list(
    count = count,
    diagnostics = c(
      dose = a, caliper = caliper, gps_weight = gps_weight, templates = n,
      eligible_rows = length(candidates), n_matched = n_matched, unique_donors = unique_donors,
      max_reuse = max_reuse, donor_ess = ess, gps_outside_fraction = outside,
      smd_c1 = smd[1], smd_c2 = smd[2], smd_c1_squared = smd[3],
      insufficient = n_matched < n || ess < min_ess
    )
  )
}

gps_bin_centers <- function(x, caliper) {
  # Wu et al. Algorithm 1, step 2: disjoint bins of width 2 * delta
  # over the observed exposure range. Evaluation doses are probes only;
  # inserting them into this grid changes donor multiplicities.
  count <- max(1L, floor(diff(range(x)) / (2 * caliper) + 0.5))
  min(x) + caliper + 2 * caliper * seq.int(0L, count - 1L)
}

gps_global_balance <- function(x, covariates, reuse) {
  total <- sum(reuse)
  if (total <= 0) return(rep(Inf, ncol(covariates)))
  dx <- x - sum(reuse * x) / total
  dc <- sweep(covariates, 2L, colSums(covariates * reuse) / total, "-")
  denominator <- sqrt(sum(reuse * dx^2) * colSums(reuse * dc^2))
  abs(colSums(reuse * dx * dc) / denominator)
}

gps_basb <- function(x, covariates, reuse, K = 5L) {
  # Wu et al., Section 3.2 and Supplement S.3.4: compare each exposure
  # quintile with the remaining matched data. Define blocks from the input
  # exposure distribution, fixed across candidate designs. Matching counts
  # enter the covariate standardization and the within/outside-block means.
  covariates <- as.matrix(covariates)
  basb <- matrix(Inf, K, ncol(covariates),
    dimnames = list(paste0("quintile", seq_len(K)), colnames(covariates)))
  if (length(x) != nrow(covariates) || length(reuse) != length(x) ||
      any(!is.finite(x)) || any(!is.finite(covariates)) ||
      any(!is.finite(reuse) | reuse < 0) || sum(reuse) <= 0) return(basb)
  breaks <- unname(quantile(x, probs = seq(0, 1, length.out = K + 1L)))
  if (any(!is.finite(breaks)) || any(diff(breaks) <= 0)) return(basb)
  block <- cut(x, breaks = breaks, include.lowest = TRUE, labels = FALSE)

  weights <- reuse / sum(reuse)
  centered <- sweep(covariates, 2L, colSums(covariates * weights), "-")
  covariance <- crossprod(centered * sqrt(weights))
  if (any(!is.finite(covariance))) return(basb)
  spectrum <- eigen(covariance, symmetric = TRUE)
  if (any(!is.finite(spectrum$values) | spectrum$values <= 0)) return(basb)
  # Symmetric inverse square root S_C^(-1/2), as in the paper's C-dagger.
  standardized <- sweep(centered %*% spectrum$vectors, 2L,
                         sqrt(spectrum$values), "/") %*% t(spectrum$vectors)
  if (any(!is.finite(standardized))) return(basb)
  for (k in seq_len(K)) {
    inside <- block == k
    inside_count <- sum(reuse[inside])
    outside_count <- sum(reuse[!inside])
    if (inside_count <= 0 || outside_count <= 0) next
    basb[k, ] <- abs(
      colSums(standardized[inside, , drop = FALSE] * reuse[inside]) / inside_count -
      colSums(standardized[!inside, , drop = FALSE] * reuse[!inside]) / outside_count)
  }
  basb
}

gps_candidate_rank <- function(supported, mean_abs_cor, balance_passed) {
  passed <- all(supported) && isTRUE(balance_passed)
  score <- if (is.finite(mean_abs_cor)) mean_abs_cor else Inf
  # Preserve support priority; among accepted designs minimize mean |cor|.
  c(-sum(supported), -as.integer(passed), score)
}

gps_rank_better <- function(candidate, incumbent) {
  if (is.null(incumbent)) return(TRUE)
  different <- which(candidate != incumbent)
  length(different) > 0L && candidate[different[1]] < incumbent[different[1]]
}

gps_design <- function(data, x, settings, diagnostics = TRUE, fixed = NULL) {
  # A design-stage API: no outcomes, offsets, validation truth or potential
  # outcomes can be passed into candidate fitting or selection.
  # `fixed` (trees, caliper, gps_weight chosen on the full sample)
  # replaces the tuning search, so a bootstrap refit refits the GPS, matches
  # and smooths without repeating the 800-candidate search.
  if (!is.null(fixed)) {
    settings$gps_tree_candidates <- as.integer(fixed$trees)
    settings$gps_calipers <- fixed$caliper
    settings$gps_weights <- fixed$gps_weight
  }
  if (!is.data.frame(data) || !setequal(names(data), c("id", "C1", "C2")) || ncol(data) != 3L)
    stop("GPS design accepts only id, C1 and C2, with exposure supplied separately.")
  failed <- function(reason) list(x = x, reuse = rep(0, nrow(data)),
    bandwidth = settings$bandwidth, passed = FALSE, design_failed = TRUE,
    failure = reason, diagnostics = NULL, selected = NULL,
    search_candidates = 0L, search_passed = 0L)
  if (length(x) != nrow(data) || length(x) < 2L || any(!is.finite(x)) || diff(range(x)) <= 0)
    return(failed("invalid_or_rank_deficient_calibrated_exposure"))
  if (any(!is.finite(as.matrix(data))) || any(data$id < 1 | data$id != as.integer(data$id)))
    return(failed("invalid_design_covariates_or_area_ids"))
  covariates <- cbind(C1 = data$C1, C2 = data$C2, C1_squared = data$C1^2)
  standardized <- scale(covariates)
  if (any(!is.finite(standardized))) return(failed("constant_or_invalid_design_covariates"))
  trees_grid <- settings$gps_tree_candidates
  if (is.null(trees_grid)) trees_grid <- settings$gps_trees
  domain <- settings$gps_grid_domain
  if (is.null(domain)) domain <- "observed"
  if (!domain %in% c("observed", "evaluation")) stop("Unknown GPS matching domain.")
  local_threshold <- settings$gps_local_balance_threshold
  if (is.null(local_threshold)) local_threshold <- .20
  if (!length(trees_grid) || any(!is.finite(trees_grid) | trees_grid < 1 | trees_grid != as.integer(trees_grid)) ||
      !length(settings$gps_calipers) || any(!is.finite(settings$gps_calipers) | settings$gps_calipers <= 0) ||
      !length(settings$gps_weights) || any(!is.finite(settings$gps_weights) | settings$gps_weights < 0 | settings$gps_weights > 1) ||
      !is.finite(settings$gps_balance_threshold) || settings$gps_balance_threshold <= 0 ||
      !is.finite(local_threshold) || local_threshold <= 0)
    stop("Invalid GPS search grid or balance threshold.")
  limits <- if (domain == "observed") range(x) else range(doses) + c(-1, 1) * 3 * settings$bandwidth
  # One boosted path supplies all candidate normal mean models. Model size,
  # caliper and GPS weight are chosen exclusively by exposure/covariate balance.
  fit <- gbm::gbm.fit(covariates, x, distribution = "gaussian",
    n.trees = max(trees_grid), interaction.depth = 2L, n.minobsinnode = 5L,
    shrinkage = .05, bag.fraction = 1, verbose = FALSE)
  x_span <- diff(range(x))
  best <- NULL
  searched <- passed_count <- 0L
  for (trees in trees_grid) {
    mean_x <- if (trees == max(trees_grid)) fit$fit else
      as.vector(predict(fit, covariates, n.trees = trees))
    sd_x <- sd(x - mean_x)
    if (!is.finite(sd_x) || sd_x <= 0) next
    gps <- dnorm(x, mean_x, sd_x)
    gps_span <- max(diff(range(gps)), .Machine$double.eps)
    gps <- gps / gps_span
    donor_order <- order(gps)
    match_at <- function(a, caliper, gps_weight, diagnose = TRUE) {
      target <- dnorm(a, mean_x, sd_x) / gps_span
      gps_matches(x, gps, target, donor_order, a, caliper, gps_weight,
        x_span, standardized, data$id, settings$gps_min_ess, diagnose)
    }
    for (caliper in settings$gps_calipers) for (gps_weight in settings$gps_weights) {
      probes <- lapply(doses, match_at, caliper = caliper, gps_weight = gps_weight)
      probe <- do.call(rbind, lapply(probes, `[[`, "diagnostics"))
      bins <- max(1L, floor(diff(limits) / (2 * caliper) + .5))
      grid <- limits[1] + caliper + 2 * caliper * seq.int(0L, bins - 1L)
      matched <- lapply(grid, match_at, caliper = caliper, gps_weight = gps_weight, diagnose = FALSE)
      reuse <- Reduce("+", lapply(matched, `[[`, "count"))
      global <- gps_global_balance(x, covariates, reuse)
      global_mean <- if (all(is.finite(global))) mean(global) else Inf
      basb <- gps_basb(x, covariates, reuse)
      block_mean_basb <- rowMeans(basb)
      global_pass <- is.finite(global_mean) && global_mean < settings$gps_balance_threshold
      local_pass <- all(is.finite(block_mean_basb)) && all(block_mean_basb < local_threshold)
      local <- kernel <- matrix(NA_real_, length(doses), ncol(covariates))
      ess <- numeric(length(doses))
      for (j in seq_along(doses)) {
        mass <- reuse * dnorm((x - doses[j]) / settings$bandwidth)
        total <- sum(mass)
        ess[j] <- if (total > 0) total^2 / sum(rowsum(mass, data$id)^2) else 0
        if (total > 0) kernel[j, ] <- colSums(standardized * mass) / total
        # Retain target-mean SMDs as diagnostics and their finiteness as the
        # existing smoother-support check. BASB supplies the local balance
        # acceptance test; these SMD values are not compared with its cutoff.
        local[j, ] <- vapply(seq_len(ncol(covariates)), function(k)
          local_linear(x, standardized[, k], doses[j], settings$bandwidth, reuse)$rate, numeric(1))
      }
      supported <- probe[, "insufficient"] == 0 & ess >= settings$gps_min_ess & apply(is.finite(local), 1, all)
      normalized <- c(global_mean / settings$gps_balance_threshold, block_mean_basb / local_threshold)
      ranking <- gps_candidate_rank(supported, global_mean, global_pass && local_pass)
      passed <- ranking[2] == -1
      searched <- searched + 1L
      passed_count <- passed_count + as.integer(passed)
      if (gps_rank_better(ranking, if (is.null(best)) NULL else best$ranking))
        best <- list(reuse = reuse, grid = grid, probe = probe, global = global,
          global_mean = global_mean, basb = basb, block_mean_basb = block_mean_basb,
          normalized = normalized,
          local = local, kernel = kernel, ess = ess, supported = supported,
          passed = passed, ranking = ranking, trees = trees,
          caliper = caliper, gps_weight = gps_weight)
    }
  }
  if (is.null(best)) return(failed("no_finite_gps_candidate"))
  global_pass <- is.finite(best$global_mean) && best$global_mean < settings$gps_balance_threshold
  local_pass <- all(is.finite(best$block_mean_basb)) && all(best$block_mean_basb < local_threshold)
  reason <- c(if (!all(best$supported)) "insufficient_local_support",
    if (!global_pass) "global_covariate_imbalance", if (!local_pass) "local_covariate_imbalance")
  reason <- paste(reason, collapse = ";")
  selected <- data.frame(trees = best$trees, caliper = best$caliper, gps_weight = best$gps_weight,
    domain = domain, supported = sum(best$supported), passed = best$passed,
    score = max(best$normalized), mean_score = mean(best$normalized),
    mean_abs_cor = best$global_mean)
  info <- NULL
  if (diagnostics) {
    info <- as.data.frame(best$probe)
    info$insufficient <- !best$supported
    info$gps_trees <- best$trees
    info$matching_domain <- domain
    info$grid_min <- min(best$grid); info$grid_max <- max(best$grid)
    info$matched_bins <- length(best$grid)
    info$global_abs_cor_c1 <- best$global[1]
    info$global_abs_cor_c2 <- best$global[2]
    info$global_abs_cor_c1_squared <- best$global[3]
    info$global_mean_abs_cor <- best$global_mean
    for (k in seq_len(nrow(best$basb))) {
      prefix <- paste0("basb_quintile", k, "_")
      info[[paste0(prefix, "mean")]] <- best$block_mean_basb[k]
      for (j in seq_len(ncol(best$basb)))
        info[[paste0(prefix, tolower(colnames(best$basb)[j]))]] <- best$basb[k, j]
    }
    info$smooth_donor_ess <- best$ess
    info$smooth_smd_c1 <- best$kernel[, 1]
    info$smooth_smd_c2 <- best$kernel[, 2]
    info$smooth_smd_c1_squared <- best$kernel[, 3]
    info$local_linear_smd_c1 <- best$local[, 1]
    info$local_linear_smd_c2 <- best$local[, 2]
    info$local_linear_smd_c1_squared <- best$local[, 3]
    info$global_balance_passed <- global_pass
    info$local_balance_passed <- local_pass
    info$balance_passed <- best$passed
    info$search_candidates <- searched
    info$search_passed <- passed_count
    info$max_normalized_imbalance <- max(best$normalized)
    info$mean_normalized_imbalance <- mean(best$normalized)
    info$design_failure <- reason
  }
  list(x = x, reuse = best$reuse, bandwidth = settings$bandwidth,
    passed = best$passed, design_failed = !best$passed, failure = reason,
    diagnostics = info, selected = selected, search_candidates = searched,
    search_passed = passed_count)
}

gps_outcome <- function(design, rate, require_balance = TRUE) {
  if (length(rate) != length(design$x)) stop("Rate and GPS design lengths differ.")
  raw <- rep(NA_real_, length(doses))
  if (all(is.finite(rate)) && all(is.finite(design$x)) && any(design$reuse > 0))
    raw <- vapply(doses, function(a)
      local_linear(design$x, rate, a, design$bandwidth, design$reuse)$rate, numeric(1))
  accepted <- raw
  if (isTRUE(require_balance) && !isTRUE(design$passed)) accepted[] <- NA_real_
  list(rates = accepted, diagnostic_rates = raw)
}

gps_curve <- function(data, x, settings, diagnostics = TRUE, fixed = NULL) {
  design <- gps_design(data[c("id", "C1", "C2")], x, settings, diagnostics, fixed)
  require_balance <- settings$gps_require_balance
  if (is.null(require_balance)) require_balance <- TRUE
  outcome <- gps_outcome(design, data$R, require_balance)
  c(outcome, list(diagnostics = design$diagnostics, design_failed = design$design_failed,
    failure = design$failure, selected = design$selected))
}

gps_analysis <- function(data, x, settings, bootstrap = NULL, quadratic = NULL) {
  point <- gps_curve(data, x, settings)
  result <- log_contrasts(point$rates)
  diagnostic_contrasts <- log_contrasts(point$diagnostic_rates)
  valid_draws <- rep(NA_integer_, nrow(result))
  balanced_draws <- rep(NA_integer_, nrow(result))
  bootstrap_errors <- bootstrap_design_failures <- 0L
  if (!is.null(bootstrap) && !isTRUE(point$design_failed) && any(is.finite(result$estimate))) {
    draws <- matrix(NA_real_, ncol(bootstrap), nrow(result))
    balanced <- rep(FALSE, ncol(bootstrap))
    # Tuning (trees, caliper, GPS weight) is fixed at the values
    # selected on the full sample; each refit still refits the boosted GPS,
    # repeats matching and smoothing, and (for RC-GPS) refits calibration.
    fixed <- if (isFALSE(settings$boot_fixed_tuning) || is.null(point$selected)) NULL else
      as.list(point$selected[c("trees", "caliper", "gps_weight")])
    for (b in seq_len(ncol(bootstrap))) {
      rows <- bootstrap[, b]
      resample <- data[rows, , drop = FALSE]
      draws[b, ] <- tryCatch({
        xb <- if (is.null(quadratic)) x[rows] else calibrate_ols(resample, quadratic)
        resampled <- gps_curve(resample, xb, settings, diagnostics = FALSE, fixed = fixed)
        if (isTRUE(resampled$design_failed)) bootstrap_design_failures <- bootstrap_design_failures + 1L
        balanced[b] <- !isTRUE(resampled$design_failed)
        # Keep all finite raw candidates in the variance calculation; never
        # condition the bootstrap variance on passing a balance threshold.
        log_contrasts(resampled$diagnostic_rates)$estimate
      }, error = function(e) {
        bootstrap_errors <<- bootstrap_errors + 1L
        rep(NA_real_, nrow(result))
      })
    }
    valid_draws <- colSums(is.finite(draws))
    balanced_draws <- colSums(is.finite(draws) & balanced)
    m_over_n <- nrow(bootstrap) / nrow(data)
    minimum <- max(2L, ceiling(settings$boot_min_fraction * ncol(bootstrap)))
    for (j in which(valid_draws >= minimum & is.finite(diagnostic_contrasts$estimate))) {
      boot <- draws[is.finite(draws[, j]), j]
      # Wu et al. Section 3.4 uses the empirical variance (denominator B).
      variance <- m_over_n * mean((boot - mean(boot))^2)
      diagnostic_contrasts$variance[j] <- variance
      # The balance gate is off by default (boot_require_balance);
      # balanced_draws is still reported as a diagnostic.
      if ((!isTRUE(settings$boot_require_balance) || balanced_draws[j] >= minimum) &&
          is.finite(result$estimate[j])) result$variance[j] <- variance
    }
  }
  point_failure <- ifelse(is.finite(result$estimate), "", "unsupported_or_nonpositive_rate")
  if (!is.null(point$failure) && nzchar(point$failure)) point_failure[] <- point$failure
  interval_failure <- ifelse(is.finite(result$variance), "",
                             if (is.null(bootstrap)) "not_evaluated" else "insufficient_usable_bootstrap_draws")
  if (!is.null(bootstrap) && isTRUE(settings$boot_require_balance)) {
    minimum <- max(2L, ceiling(settings$boot_min_fraction * ncol(bootstrap)))
    insufficient_balance <- is.finite(valid_draws) & valid_draws >= minimum &
      is.finite(balanced_draws) & balanced_draws < minimum
    interval_failure[insufficient_balance] <- "insufficient_balanced_bootstrap_draws"
  }
  interval_failure[nzchar(point_failure)] <- "point_estimate_unavailable"
  list(contrasts = add_intervals(result), rates = point$rates,
       diagnostic_contrasts = add_intervals(diagnostic_contrasts), diagnostic_rates = point$diagnostic_rates,
       gps = point$diagnostics, usable_draws = valid_draws, balanced_draws = balanced_draws,
       point_failure = point_failure, interval_failure = interval_failure,
       design_failed = isTRUE(point$design_failed), design_failure = point$failure,
       bootstrap_errors = bootstrap_errors, bootstrap_design_failures = bootstrap_design_failures)
}
