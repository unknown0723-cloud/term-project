from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

from equilibrium import find_equivalence_volume, ph_weak_acid_titration
from fitting import fit_arrhenius, fit_first_order_k
from kinetics import simulate_first_order_decay


def run_demo() -> None:
    out_dir = Path("outputs")
    out_dir.mkdir(exist_ok=True)

    # 1. 滴定曲線與等當點
    vb = np.linspace(0.1, 100.0, 200)
    ph = np.array([ph_weak_acid_titration(0.1, 50.0, 1.8e-5, 0.1, v) for v in vb])
    v_eq = find_equivalence_volume(vb, ph)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(vb, ph, label="Exact pH")
    ax.axvline(v_eq, color="r", linestyle="--", label=f"Est. Eq. Vol ≈ {v_eq:.1f} mL")
    ax.set_xlabel("NaOH Volume (mL)")
    ax.set_ylabel("pH")
    ax.set_title("Weak Acid Titration Curve")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / "titration_curve.png", dpi=200)
    plt.close(fig)

    # 2. 多溫度動力學模擬 + 擬合 + Arrhenius
    temps_c = np.array([25.0, 35.0, 45.0, 55.0])
    temps_k = temps_c + 273.15
    true_ea = 55_000.0
    true_a = 2.0e7
    r_gas = 8.314462618

    k_fitted = []
    for idx, tk in enumerate(temps_k):
        k_true = true_a * np.exp(-true_ea / (r_gas * tk))
        t, c_noisy = simulate_first_order_decay((0, 60), 1.0, k_true, noise_std=0.015, seed=10 + idx)
        _, k_est, resid = fit_first_order_k(t, c_noisy)
        k_fitted.append(k_est)

        if idx == 1:  # 存一張代表性擬合與殘差圖
            fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
            ax1.scatter(t, c_noisy, s=16, label="Noisy Data")
            ax1.plot(t, c_noisy - resid, label=f"Fit (k={k_est:.4f})")
            ax1.set_ylabel("Concentration (M)")
            ax1.set_title(f"Kinetic Fit at {temps_c[idx]:.0f} °C")
            ax1.legend()

            ax2.axhline(0, color="gray", linestyle=":")
            ax2.plot(t, resid, "o-", markersize=3)
            ax2.set_xlabel("Time (s)")
            ax2.set_ylabel("Residual")
            fig.tight_layout()
            fig.savefig(out_dir / "kinetic_fit_residual.png", dpi=200)
            plt.close(fig)

    arr = fit_arrhenius(temps_k, np.array(k_fitted))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    inv_t = 1.0 / temps_k
    ax.scatter(inv_t, np.log(k_fitted), label="Fitted ln(k)")
    ax.plot(inv_t, arr["slope"] * inv_t + arr["intercept"], "--", label=f"Ea ≈ {arr['Ea_kJ_mol']:.2f} kJ/mol")
    ax.set_xlabel("1/T (1/K)")
    ax.set_ylabel("ln(k)")
    ax.set_title(f"Arrhenius Plot (R² = {arr['R2']:.4f})")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / "arrhenius_plot.png", dpi=200)
    plt.close(fig)

    print(f"Done. Estimated Ea = {arr['Ea_kJ_mol']:.2f} kJ/mol, R2 = {arr['R2']:.4f}")


if __name__ == "__main__":
    run_demo()