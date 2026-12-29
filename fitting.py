import numpy as np
from scipy.optimize import curve_fit

R_GAS = 8.314462618  # J/(mol*K)


def fit_first_order_k(t: np.ndarray, c: np.ndarray) -> tuple[float, float, np.ndarray]:
    """非線性最小平方擬合 C(t) = C0 * exp(-k * t)，回傳 (c0_fit, k_fit, residuals)。"""
    model = lambda time, c0, k: c0 * np.exp(-k * time)
    p0 = [max(c[0], 1e-6), 0.05]
    popt, _ = curve_fit(model, t, c, p0=p0, bounds=(0.0, np.inf))
    c_pred = model(t, *popt)
    residuals = c - c_pred
    return float(popt[0]), float(popt[1]), residuals


def fit_arrhenius(temps_k: np.ndarray, k_values: np.ndarray) -> dict[str, float]:
    """以 ln(k) = ln(A) - (Ea/R)*(1/T) 擬合 Arrhenius 參數。"""
    inv_t = 1.0 / temps_k
    ln_k = np.log(k_values)
    slope, intercept = np.polyfit(inv_t, ln_k, deg=1)

    ea_j_mol = -slope * R_GAS
    a_factor = float(np.exp(intercept))

    pred_ln_k = slope * inv_t + intercept
    ss_res = float(np.sum((ln_k - pred_ln_k) ** 2))
    ss_tot = float(np.sum((ln_k - np.mean(ln_k)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0

    return {
        "Ea_kJ_mol": ea_j_mol / 1000.0,
        "A": a_factor,
        "R2": r2,
        "slope": float(slope),
        "intercept": float(intercept),
    }