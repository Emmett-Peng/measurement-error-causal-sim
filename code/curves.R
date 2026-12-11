local_linear <- function(x, y, dose, bandwidth, weights) {
  # Center and rescale X so the intercept is the curve estimate at the dose.
  u <- (x - dose) / bandwidth
  w <- weights * dnorm(u)
  s0 <- sum(w)
  s1 <- sum(w * u)
  s2 <- sum(w * u^2)
  determinant <- s0 * s2 - s1^2
  if (determinant <= 1e-12 * s0^2) {
    return(list(rate = NA_real_, leverage = rep(NA_real_, length(x)),
                residuals = rep(NA_real_, length(x))))
  }
  leverage <- w * (s2 - s1 * u) / determinant
  rate <- sum(leverage * y)
  slope <- sum(w * (s0 * u - s1) * y) / determinant
  list(rate = rate, leverage = leverage, residuals = y - rate - slope * u)
}

log_contrasts <- function(rates, covariance = NULL) {
  result <- data.frame(contrast = rownames(contrast_weights),
                       estimate = NA_real_, variance = NA_real_)
  for (j in seq_len(nrow(contrast_weights))) {
    used <- contrast_weights[j, ] != 0
    mu <- rates[used]
    if (any(!is.finite(mu) | mu <= 0)) next
    contrast <- contrast_weights[j, used]
    result$estimate[j] <- sum(contrast * log(mu))
    if (!is.null(covariance)) {
      gradient <- contrast / mu
      result$variance[j] <- drop(crossprod(gradient, covariance[used, used] %*% gradient))
    }
  }
  result
}

add_intervals <- function(result, critical = qnorm(0.975)) {
  # A negative variance is a failed variance calculation, not zero
  # uncertainty. Do not silently turn it into a zero-width interval.
  result$variance[!is.finite(result$variance) | result$variance < 0] <- NA_real_
  result$se <- sqrt(result$variance)
  result$lower <- result$estimate - critical * result$se
  result$upper <- result$estimate + critical * result$se
  result
}
