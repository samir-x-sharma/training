import numpy as np

def cme_conversion_factor(coupon_rate: float, full_years: int, rem_months: int) -> float:
    q_months = (rem_months // 3) * 3
    n_half_years = full_years * 2 + (1 if q_months >= 6 else 0)
    z = q_months % 6
    c_semi = coupon_rate / 2.0
    v = 1.03 ** (-n_half_years)
    cf = (1.03 ** (-z / 6.0)) * (c_semi + (c_semi / 0.06) * (1.0 - v) + v) - c_semi * ((6.0 - z) / 6.0)
    return round(float(cf), 4)

def evaluate_deliverable_basket(futures_price: float, repo_rate: float, days_to_delivery: int, bonds: list[dict]) -> list[dict]:
    tau = days_to_delivery / 360.0
    results = []
    for b in bonds:
        cf, p_clean, ai_0, ai_t = b["cf"], b["clean_price"], b["ai_spot"], b["ai_delivery"]
        coupon = b.get("interim_coupon", 0.0)
        tau_c = b.get("days_coupon_to_delivery", 0) / 360.0
        invoice_delivery = futures_price * cf + ai_t
        dirty_spot = p_clean + ai_0
        coupon_fv = coupon * (1.0 + repo_rate * tau_c)
        f_theo = (dirty_spot * (1.0 + repo_rate * tau) - coupon_fv - ai_t) / cf
        irr = ((invoice_delivery + coupon_fv - dirty_spot) / dirty_spot) * (360.0 / days_to_delivery)
        results.append({
            "cusip": b["cusip"],
            "cf": cf,
            "gross_basis_32nds": round((p_clean - futures_price * cf) * 32.0, 3),
            "net_basis_32nds": round((f_theo - futures_price) * cf * 32.0, 3),
            "implied_repo_pct": round(irr * 100.0, 4)
        })
    return sorted(results, key=lambda x: x["implied_repo_pct"], reverse=True)
