import numpy as np

def run_dual_sleeve_simulation(mid_px, z_score, obi_multi, xi_trend, atr_pts, is_blackout, session_id,
                               initial_equity=100_000.0, point_value=1000.0, tick_size=0.015625,
                               fee_per_side=1.50, slippage_ticks=0.25, z_entry=1.85, obi_thresh=0.18,
                               trend_gate=0.65, max_hold_bars=35, vol_target_pct=0.0075, daily_dd_limit_pct=0.015):
    T = len(mid_px)
    pos, entry_px, hold_bars, equity, day_start = 0, 0.0, 0, initial_equity, initial_equity
    daily_locked = False
    eq_curve, positions = np.empty(T), np.zeros(T, dtype=np.int32)
    eq_curve[0] = initial_equity
    rt_cost = 2.0 * fee_per_side + slippage_ticks * (tick_size * point_value)
    for t in range(1, T):
        if session_id[t] != session_id[t - 1]:
            day_start, daily_locked = equity, False
        unreal = pos * (mid_px[t] - entry_px) * point_value if pos != 0 else 0.0
        if (equity - day_start) + unreal <= -daily_dd_limit_pct * day_start:
            daily_locked = True
        is_eod = (t == T - 1) or (session_id[t + 1] != session_id[t])
        if pos != 0:
            hold_bars += 1
            reverted = (pos > 0 and z_score[t] >= -0.25) or (pos < 0 and z_score[t] <= 0.25)
            if is_eod or is_blackout[t] or daily_locked or reverted or hold_bars >= max_hold_bars or xi_trend[t] >= trend_gate:
                equity += pos * (mid_px[t] - entry_px) * point_value - abs(pos) * rt_cost
                pos, entry_px, hold_bars = 0, 0.0, 0
        if pos == 0 and not (is_eod or is_blackout[t] or daily_locked) and xi_trend[t] < trend_gate:
            size = max(int(np.floor((equity * vol_target_pct) / max(2.0 * atr_pts[t] * point_value, tick_size * point_value))), 1)
            if z_score[t] <= -z_entry and obi_multi[t] >= obi_thresh:
                pos, entry_px, hold_bars = size, mid_px[t], 0
            elif z_score[t] >= z_entry and obi_multi[t] <= -obi_thresh:
                pos, entry_px, hold_bars = -size, mid_px[t], 0
        positions[t] = pos
        eq_curve[t] = equity + (pos * (mid_px[t] - entry_px) * point_value if pos != 0 else 0.0)
    return {"equity": eq_curve, "position": positions}
