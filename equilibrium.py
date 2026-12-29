import numpy as np
from scipy.optimize import brentq


def ph_weak_acid_titration(
    ca: float,
    va_ml: float,
    ka: float,
    cb: float,
    vb_ml: float,
    kw: float = 1e-14,
) -> float:
    """計算弱酸以強鹼滴定後的精確 pH 值。"""
    vt = va_ml + vb_ml          # 總體積 = 原本酸的體積 + 加進去的鹼的體積
    ca_dil = ca * va_ml / vt    # 稀釋後的酸濃度（C1*V1 / V2）
    cb_dil = cb * vb_ml / vt    # 稀釋後的鹼濃度

    def charge_balance(ph: float) -> float:
        h = 10.0 ** (-ph)                 # 由 pH 反推 [H+]
        oh = kw / h                       # 由 Kw = [H+][OH-] 算 [OH-]
        a_minus = ca_dil * ka / (h + ka)  # 算解離出來的酸根 [A-]
        return (h + cb_dil) - (a_minus + oh)  # 正電荷總和 - 負電荷總和

    return float(brentq(charge_balance, 0.0, 14.0))


def find_equivalence_volume(vb_grid: np.ndarray, ph_grid: np.ndarray) -> float:
    """以一階數值微分最大值估計等當點（當量點）體積。"""
    dph_dv = np.gradient(ph_grid, vb_grid)   # 算每個點 pH 對體積的斜率（ΔpH / ΔV）
    idx = int(np.argmax(np.abs(dph_dv)))     # 找出斜率絕對值最大的那個位置編號
    return float(vb_grid[idx])               # 回傳那個位置對應的鹼體積