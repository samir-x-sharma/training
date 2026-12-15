calibrate_ou_halflife <- function(spread_series, dt_minutes = 1.0) {
  n <- length(spread_series)
  x_lag <- spread_series[-n]
  dx <- diff(spread_series)
  fit <- lm.fit(x = cbind(1, x_lag), y = dx)
  alpha <- unname(fit$coefficients[1]); beta <- unname(fit$coefficients[2])
  if (beta >= 0.0 || beta <= -1.0) return(list(theta = 0.0, mu = NA_real_, half_life_min = Inf, is_stationary = FALSE))
  theta <- -log(1.0 + beta) / dt_minutes
  list(theta = theta, mu = -alpha / beta, half_life_min = log(2.0) / theta, is_stationary = TRUE)
}

hamilton_regime_filter <- function(returns, mu_states = c(0.0, 0.0), sigma_states = c(0.00025, 0.00085), p00 = 0.97, p11 = 0.94) {
  T_len <- length(returns)
  P <- matrix(c(p00, 1.0 - p11, 1.0 - p00, p11), nrow = 2, ncol = 2)
  xi_prev <- c((1.0 - p11) / (2.0 - p00 - p11), (1.0 - p00) / (2.0 - p00 - p11))
  xi_1_out <- numeric(T_len)
  for (t in seq_len(T_len)) {
    xi_pred <- as.numeric(t(P) %*% xi_prev)
    lik <- pmax(dnorm(returns[t], mean = mu_states, sd = sigma_states), 1e-300)
    xi_curr <- (lik * xi_pred) / sum(lik * xi_pred)
    xi_1_out[t] <- xi_curr[2]; xi_prev <- xi_curr
  }
  return(xi_1_out)
}
