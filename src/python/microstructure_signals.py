import numpy as np

def compute_lob_features(bid_px: np.ndarray, ask_px: np.ndarray, bid_sz_levels: np.ndarray, ask_sz_levels: np.ndarray, decay_lambda: float = 0.5) -> dict[str, np.ndarray]:
    K = bid_sz_levels.shape[1]
    weights = np.exp(-decay_lambda * np.arange(K))
    v_b1, v_a1 = bid_sz_levels[:, 0], ask_sz_levels[:, 0]
    obi_top = (v_b1 - v_a1) / np.maximum(v_b1 + v_a1, 1e-9)
    mid_px = 0.5 * (bid_px + ask_px)
    microprice = mid_px + 0.5 * (ask_px - bid_px) * obi_top
    w_bid, w_ask = bid_sz_levels @ weights, ask_sz_levels @ weights
    obi_multi = (w_bid - w_ask) / np.maximum(w_bid + w_ask, 1e-9)
    return {"mid_price": mid_px, "microprice": microprice, "obi_top": obi_top, "obi_multi": obi_multi}

def compute_session_vwap_zscore(trade_px: np.ndarray, trade_vol: np.ndarray, session_id: np.ndarray, sigma_min: float = 0.015625) -> dict[str, np.ndarray]:
    n = len(trade_px)
    vwap, vwap_sd, z_score = np.empty(n), np.empty(n), np.empty(n)
    change_idx = np.append(np.flatnonzero(np.diff(session_id, prepend=session_id[0] - 1) != 0), n)
    for i in range(len(change_idx) - 1):
        s, e = change_idx[i], change_idx[i + 1]
        p, v = trade_px[s:e], trade_vol[s:e]
        s0, s1, s2 = np.cumsum(v), np.cumsum(p * v), np.cumsum((p ** 2) * v)
        sess_vwap = s1 / s0
        sess_sd = np.sqrt(np.maximum((s2 / s0) - (sess_vwap ** 2), 0.0))
        vwap[s:e], vwap_sd[s:e] = sess_vwap, sess_sd
        z_score[s:e] = (p - sess_vwap) / np.maximum(sess_sd, sigma_min)
    return {"vwap": vwap, "vwap_sd": vwap_sd, "z_score": z_score}
