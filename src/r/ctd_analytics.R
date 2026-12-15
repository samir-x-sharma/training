library(data.table)

cme_conversion_factor <- function(coupon_rate, full_years, rem_months) {
  q_months <- (rem_months %/% 3L) * 3L
  n_half <- full_years * 2L + ifelse(q_months >= 6L, 1L, 0L)
  z <- q_months %% 6L
  c_semi <- coupon_rate / 2.0
  v <- 1.03^(-n_half)
  cf <- (1.03^(-z / 6.0)) * (c_semi + (c_semi / 0.06) * (1.0 - v) + v) - c_semi * ((6.0 - z) / 6.0)
  return(round(cf, 4))
}
