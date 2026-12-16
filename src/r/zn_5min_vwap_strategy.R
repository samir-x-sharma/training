# ==============================================================================
# SDM Analytics LLC — Intraday 5-Minute ZN Treasury Futures VWAP Mean-Reversion
# Module: zn_5min_vwap_strategy.R
# Author: SDM Analytics LLC (New York, NY)
# Description:
#   Vectorized R (data.table) implementation of a 5-minute CME 10-Year U.S.
#   Treasury Note (ZN) intraday mean-reversion strategy anchored to the 08:20 ET
#   cash open VWAP, incorporating Ornstein-Uhlenbeck half-life calibration,
#   Hamilton 2-state regime gating, macro event blackouts, and deterministic
#   risk governance ($10,000 baseline account, 1-contract cap, -$300 daily stop).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------------------------------------------------------
# 1. Session-Anchored VWAP & Dynamic Standard Deviation Bands (08:20 ET Anchor)
# ------------------------------------------------------------------------------
compute_session_vwap_zscore <- function(dt,
                                        session_start = "08:20:00",
                                        min_bars = 6L) {
  stopifnot(is.data.table(dt))
  dt <- copy(dt)
  setorder(dt, timestamp)

  dt[, ts_et := as.POSIXct(timestamp, tz = "America/New_York")]
  dt[, time_str := format(ts_et, "%H:%M:%S")]
  dt[, cal_date := as.Date(ts_et, tz = "America/New_York")]

  dt[, is_anchor := (time_str == session_start)]
  dt[, session_id := cumsum(is_anchor)]
  dt[session_id == 0L, session_id := 1L]

  dt[, pv := close * volume]
  dt[, pv2 := (close^2) * volume]

  dt[, `:=`(
    cum_vol = cumsum(volume),
    cum_pv  = cumsum(pv),
    cum_pv2 = cumsum(pv2),
    bar_idx = seq_len(.N)
  ), by = session_id]

  dt[, session_vwap := fifelse(cum_vol > 0, cum_pv / cum_vol, close)]
  dt[, vwap_var := pmax(0, (cum_pv2 / pmax(cum_vol, 1)) - (session_vwap^2))]
  dt[, session_vwap_std := sqrt(vwap_var)]

  dt[, vwap_z := fifelse(
    bar_idx >= min_bars & session_vwap_std > 1e-8,
    (close - session_vwap) / session_vwap_std,
    0.0
  )]

  dt[, vwap_slope_ticks := (session_vwap - shift(session_vwap, 6L, type = "lag")) / (6.0 * 0.015625),
     by = session_id]
  dt[is.na(vwap_slope_ticks), vwap_slope_ticks := 0.0]

  dt[, c("pv", "pv2", "cum_pv", "cum_pv2", "vwap_var") := NULL]
  return(dt)
}

# ------------------------------------------------------------------------------
# 2. Ornstein-Uhlenbeck (OU) Mean-Reversion Half-Life Calibration
# ------------------------------------------------------------------------------
calibrate_ou_halflife <- function(spread_vec, dt_minutes = 5.0) {
  x <- as.numeric(na.omit(spread_vec))
  n <- length(x)
  if (n < 20L) {
    return(list(theta = NA_real_, halflife_min = NA_real_, halflife_bars = NA_real_))
  }

  x_lag <- x[1:(n - 1L)]
  dx <- diff(x)
  fit <- lm(dx ~ x_lag)
  beta <- unname(coef(fit)["x_lag"])

  if (is.na(beta) || beta >= 0) {
    return(list(theta = 0.0, halflife_min = Inf, halflife_bars = Inf))
  }

  theta <- -log(1.0 + beta) / dt_minutes
  halflife_min <- log(2.0) / theta
  halflife_bars <- halflife_min / dt_minutes

  return(list(
    beta = beta,
    theta = theta,
    halflife_min = halflife_min,
    halflife_bars = halflife_bars
  ))
}

# ------------------------------------------------------------------------------
# 3. Hamilton 2-State Gaussian Markov Regime Filter (State 1 = Balance/Range)
# ------------------------------------------------------------------------------
hamilton_regime_filter <- function(returns_vec,
                                   mu1 = 0.0, sigma1 = 0.00045,
                                   mu2 = 0.0, sigma2 = 0.00140,
                                   p11 = 0.96, p22 = 0.92) {
  n <- length(returns_vec)
  prob_state1 <- rep(0.5, n)
  xi <- c(0.5, 0.5)
  P <- matrix(c(p11, 1 - p11, 1 - p22, p22), nrow = 2, byrow = TRUE)

  for (t in seq_len(n)) {
    r <- returns_vec[t]
    if (is.na(r)) {
      prob_state1[t] <- xi[1]
      next
    }
    xi_pred <- as.numeric(t(P) %*% xi)
    lik1 <- dnorm(r, mean = mu1, sd = sigma1)
    lik2 <- dnorm(r, mean = mu2, sd = sigma2)
    denom <- xi_pred[1] * lik1 + xi_pred[2] * lik2
    if (denom <= 1e-18) {
      xi <- c(0.5, 0.5)
    } else {
      xi <- c(xi_pred[1] * lik1, xi_pred[2] * lik2) / denom
    }
    prob_state1[t] <- xi[1]
  }
  return(prob_state1)
}

# ------------------------------------------------------------------------------
# 4. Macro Blackout & Session Window Helper
# ------------------------------------------------------------------------------
is_blackout_et <- function(time_str_vec) {
  in_window <- function(t_str, start_str, end_str) {
    (t_str >= start_str) & (t_str <= end_str)
  }
  b1 <- in_window(time_str_vec, "08:25:00", "08:45:00") # CPI, NFP, PPI, Retail Sales
  b2 <- in_window(time_str_vec, "12:55:00", "13:15:00") # 10Y/30Y Treasury Auctions
  b3 <- in_window(time_str_vec, "13:55:00", "14:20:00") # FOMC Rate Decisions
  return(b1 | b2 | b3)
}

# ------------------------------------------------------------------------------
# 5. Intraday 5-Minute ZN Mean-Reversion Execution & Risk Engine
# ------------------------------------------------------------------------------
run_zn_5min_backtest <- function(dt, config = list()) {
  defaults <- list(
    symbol               = "ZN",
    tick_size            = 0.015625,   # 1/64th point
    tick_value           = 15.625,     # $15.625 per tick
    commission_rt        = 1.70,       # Round-turn all-in commission ($)
    slippage_ticks_rt    = 0.50,       # 0.25 tick entry + 0.25 tick exit ($7.8125)
    z_entry_threshold    = 2.0,        # Stretch beyond +/- 2.0 sigma
    require_reentry      = TRUE,       # Close back inside +/- 2.0 sigma
    z_exit_target        = 0.0,        # Target central session VWAP
    z_stop_loss          = 3.0,        # Hard stop at +/- 3.0 sigma
    max_hold_bars        = 6L,         # 6 bars * 5 min = 30-min OU time-stop
    trade_start_et       = "08:50:00",
    trade_end_et         = "14:45:00",
    flat_by_et           = "14:55:00",
    min_balance_prob     = 0.65,
    max_vwap_slope_ticks = 0.35,
    account_equity       = 10000.0,
    risk_per_trade_pct   = 0.015,
    max_contracts        = 1L,
    daily_loss_limit     = -300.0
  )
  cfg <- modifyList(defaults, config)

  df <- compute_session_vwap_zscore(dt, session_start = "08:20:00", min_bars = 6L)
  df[, ret := c(0.0, diff(close) / head(close, -1L))]
  df[, prob_balance := hamilton_regime_filter(ret)]
  df[, is_blackout := is_blackout_et(time_str)]
  df[, prev_z := shift(vwap_z, 1L, type = "lag"), by = session_id]
  df[is.na(prev_z), prev_z := 0.0]

  n <- nrow(df)
  pos <- 0L
  entry_price <- NA_real_
  entry_bar <- NA_integer_
  contracts <- 0L
  daily_pnl <- 0.0
  current_session <- -1L
  trades <- list()

  for (i in seq_len(n)) {
    row <- df[i]
    if (row$session_id != current_session) {
      current_session <- row$session_id
      daily_pnl <- 0.0
      pos <- 0L
    }

    t_str <- row$time_str
    price <- row$close
    z_now <- row$vwap_z
    z_prv <- row$prev_z

    if (pos != 0L) {
      bars_held <- i - entry_bar
      exit_reason <- NULL

      if (t_str >= cfg$flat_by_et) {
        exit_reason <- "FLAT_BY_CLOSE"
      } else if (row$is_blackout) {
        exit_reason <- "MACRO_BLACKOUT_EXIT"
      } else if (pos == 1L && z_now >= cfg$z_exit_target) {
        exit_reason <- "VWAP_TARGET_HIT"
      } else if (pos == -1L && z_now <= -cfg$z_exit_target) {
        exit_reason <- "VWAP_TARGET_HIT"
      } else if (pos == 1L && z_now <= -cfg$z_stop_loss) {
        exit_reason <- "HARD_STOP_3SIGMA"
      } else if (pos == -1L && z_now >= cfg$z_stop_loss) {
        exit_reason <- "HARD_STOP_3SIGMA"
      } else if (bars_held >= cfg$max_hold_bars) {
        exit_reason <- "OU_TIME_STOP_6BARS"
      }

      if (!is.null(exit_reason)) {
        gross_ticks <- pos * (price - entry_price) / cfg$tick_size
        net_ticks <- gross_ticks - cfg$slippage_ticks_rt
        net_pnl <- (net_ticks * cfg$tick_value - cfg$commission_rt) * contracts
        daily_pnl <- daily_pnl + net_pnl

        trades[[length(trades) + 1L]] <- data.table(
          session_id  = current_session,
          entry_ts    = df$ts_et[entry_bar],
          exit_ts     = row$ts_et,
          side        = fifelse(pos == 1L, "LONG", "SHORT"),
          contracts   = contracts,
          entry_price = entry_price,
          exit_price  = price,
          bars_held   = bars_held,
          net_ticks   = round(net_ticks, 3),
          net_pnl     = round(net_pnl, 2),
          exit_reason = exit_reason
        )
        pos <- 0L
        entry_price <- NA_real_
        entry_bar <- NA_integer_
        contracts <- 0L
      }
    }

    if (pos == 0L &&
        t_str >= cfg$trade_start_et &&
        t_str <= cfg$trade_end_et &&
        !row$is_blackout &&
        daily_pnl > cfg$daily_loss_limit &&
        row$prob_balance >= cfg$min_balance_prob &&
        abs(row$vwap_slope_ticks) <= cfg$max_vwap_slope_ticks) {

      long_trig <- if (cfg$require_reentry) {
        (z_prv < -cfg$z_entry_threshold) && (z_now >= -cfg$z_entry_threshold) && (z_now < -0.5)
      } else {
        (z_now <= -cfg$z_entry_threshold)
      }

      short_trig <- if (cfg$require_reentry) {
        (z_prv > cfg$z_entry_threshold) && (z_now <= cfg$z_entry_threshold) && (z_now > 0.5)
      } else {
        (z_now >= cfg$z_entry_threshold)
      }

      if (long_trig || short_trig) {
        stop_dist_price <- max(cfg$tick_size * 4, (cfg$z_stop_loss - abs(z_now)) * row$session_vwap_std)
        stop_ticks <- stop_dist_price / cfg$tick_size
        risk_dollars <- cfg$account_equity * cfg$risk_per_trade_pct
        sized_qty <- floor(risk_dollars / (stop_ticks * cfg$tick_value + cfg$commission_rt))
        contracts <- as.integer(max(1L, min(cfg$max_contracts, sized_qty)))

        pos <- fifelse(long_trig, 1L, -1L)
        entry_price <- price
        entry_bar <- i
      }
    }
  }

  trades_dt <- if (length(trades) > 0L) rbindlist(trades) else data.table()
  return(list(signals = df, trades = trades_dt, config = cfg))
}

# ------------------------------------------------------------------------------
# 6. Synthetic CME ZN 5-Minute Verification Harness
# ------------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  set.seed(20261216)
  sessions <- seq(as.Date("2026-11-02"), by = "day", length.out = 10)
  sessions <- sessions[!weekdays(sessions) %in% c("Saturday", "Sunday")]

  bar_list <- lapply(sessions, function(d) {
    ts_seq <- seq(
      from = as.POSIXct(paste(d, "08:20:00"), tz = "America/New_York"),
      to   = as.POSIXct(paste(d, "15:00:00"), tz = "America/New_York"),
      by   = "5 min"
    )
    n_b <- length(ts_seq)
    x <- numeric(n_b)
    x[1] <- 110.50
    theta <- 0.10
    sigma <- 0.022
    for (k in 2:n_b) {
      x[k] <- x[k - 1] + theta * (110.50 - x[k - 1]) + rnorm(1, 0, sigma)
    }
    close_px <- round(x / 0.015625) * 0.015625
    vol <- round(runif(n_b, 1800, 9500))
    data.table(timestamp = ts_seq, close = close_px, volume = vol)
  })

  sim_dt <- rbindlist(bar_list)
  res <- run_zn_5min_backtest(sim_dt)
  ou_fit <- calibrate_ou_halflife(res$signals$close - res$signals$session_vwap, dt_minutes = 5.0)

  cat(sprintf("Calibrated OU Half-Life: %.2f minutes (%.2f 5-min bars)\n",
              ou_fit$halflife_min, ou_fit$halflife_bars))
  cat(sprintf("Total Simulated Trades:  %d | Net PnL: $%.2f\n",
              nrow(res$trades),
              if (nrow(res$trades) > 0) sum(res$trades$net_pnl) else 0.0))
  if (nrow(res$trades) > 0) print(head(res$trades, 10))
}
