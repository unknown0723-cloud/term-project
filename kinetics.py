import numpy as np
from scipy.integrate import solve_ivp


def simulate_first_order_decay(
    t_span: tuple[float, float],
    c0: float,
    k: float,
    n_points: int = 60,
    noise_std: float = 0.0,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """模擬一級反應濃度隨時間衰減，可選擇加入高斯雜訊。"""
    t_eval = np.linspace(t_span[0], t_span[1], n_points)
    sol = solve_ivp(
        fun=lambda t, y: [-k * y[0]],
        t_span=t_span,
        y0=[c0],
        t_eval=t_eval,
        method="RK45",
    )
    c = sol.y[0].copy()
    if noise_std > 0:
        rng = np.random.default_rng(seed)
        c = np.clip(c + rng.normal(0.0, noise_std, size=c.shape), 0.0, None)
    return t_eval, c