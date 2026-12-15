library(data.table)

enrich_intraday_signals <- function(dt_ticks, decay_lambda = 0.5, sigma_min = 0.015625) {
  bid_cols <- grep("^bid_sz", names(dt_ticks), value = TRUE)
  ask_cols <- grep("^ask_sz", names(dt_ticks), value = TRUE)
  w <- exp(-decay_lambda * (0:(length(bid_cols) - 1L)))
  dt_ticks[, `:=`(mid_px = 0.5 * (bid_px + ask_px), obi_top = (bid_sz1 - ask_sz1) / pmax(bid_sz1 + ask_sz1, 1e-9))]
  dt_ticks[, microprice := mid_px + 0.5 * (ask_px - bid_px) * obi_top]
  w_bid <- as.matrix(dt_ticks[, ..bid_cols]) %*% w
  w_ask <- as.matrix(dt_ticks[, ..ask_cols]) %*% w
  dt_ticks[, obi_multi := as.numeric((w_bid - w_ask) / pmax(w_bid + w_ask, 1e-9))]
  dt_ticks[, `:=`(s0 = cumsum(trade_vol), s1 = cumsum(trade_px * trade_vol), s2 = cumsum((trade_px^2) * trade_vol)), by = session_id]
  dt_ticks[, vwap := s1 / s0]
  dt_ticks[, vwap_sd := sqrt(pmax((s2 / s0) - vwap^2, 0.0))]
  dt_ticks[, z_score := (trade_px - vwap) / pmax(vwap_sd, sigma_min)]
  dt_ticks[, c("s0", "s1", "s2") := NULL]
  return(dt_ticks)
}
