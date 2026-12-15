import numpy as np
from scipy.stats import norm

def calibrate_ou_halflife(spread_series: np.ndarray, dt_minutes: float = 1.0) -> dict[str, float]:
    x_lag, dx = spread_series[:-1], np.diff(spread_series)
    coef, _, _, _ = np.linalg.lstsq(np.column_stack([np.ones_like(x_lag), x_lag]), dx, rcond=None)
    alpha, beta = coef[0], coef[1]
    if beta >= 0.0 or beta <= -1.0:
        return {"theta": 0.0, "mu": np.nan, "half_life_min": np.inf, "is_stationary": False}
    theta = -np.log(1.0 + beta) / dt_minutes
    half_life = np.log(2.0) / theta
    sigma_eps = np.std(dx - (alpha + beta * x_lag), ddof=2)
    sigma_ou = sigma_eps * np.sqrt((2.0 * theta) / (1.0 - np.exp(-2.0 * theta * dt_minutes)))
    return {"theta": float(theta), "mu": float(-alpha / beta), "sigma": float(sigma_ou), "half_life_min": float(half_life), "is_stationary": True}

def hamilton_regime_filter(returns: np.ndarray, mu_states=(0.0, 0.0), sigma_states=(0.00020, 0.00075), p00=0.97, p11=0.94) -> np.ndarray:
    T = len(returns)
    P = np.array([[p00, 1.0 - p00], [1.0 - p11, p11]])
    xi_prev = np.array([(1.0 - p11) / (2.0 - p00 - p11), (1.0 - p00) / (2.0 - p00 - p11)])
    xi_1 = np.empty(T)
    for t in range(T):
        xi_pred = P.T @ xi_prev
        lik = np.maximum([norm.pdf(returns[t], mu_states[0], sigma_states[0]), norm.pdf(returns[t], mu_states[1], sigma_states[1])], 1e-300)
        xi_curr = (lik * xi_pred) / np.sum(lik * xi_pred)
        xi_1[t], xi_prev = xi_curr[1], xi_curr
    return xi_1
