import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ==============================================================================
# REBCO Cryogenic Epoxy Optimizer: Mesh-Graded Stack & Sweet-Spot Ranking
# Author: Abhishek Singh (https://orcid.org/0009-0004-6913-096X)
# ==============================================================================


def run_optimization(
    n_samples: int = 15000,
    seed: int = 42,
    target_contraction_ppm: float = 2850.0,
    allowed_cte_mismatch_ppm: float = 450.0,
    max_dielectric_er: float = 4.20,
    max_viscosity_pas: float = 2.50,
    sweet_max_cte_err_ppm: float = 2600.0,
    sweet_max_er: float = 4.15,
    visc_soft_scale_pas: float = 5.0,
) -> pd.DataFrame:
    np.random.seed(seed)

    matrix = {
        "contraction_ppm": 10500.0,
        "k_WmK": 0.22,
        "er": 3.10,
        "viscosity_Pas": 0.35,
    }
    hbn = {
        "contraction_ppm": 1200.0,
        "k_WmK": 45.0,
        "er": 4.10,
    }
    aln = {
        "contraction_ppm": 1400.0,
        "k_WmK": 28.0,
        "er": 8.50,
    }
    zrw = {
        "contraction_ppm": -2600.0,
        "k_WmK": 1.8,
        "er": 6.20,
    }

    def eval_single_layer(phi_hbn, phi_aln, phi_zrw):
        phi_total = phi_hbn + phi_aln + phi_zrw
        phi_mat = 1.0 - phi_total

        contraction_ppm = (
            phi_mat * matrix["contraction_ppm"]
            + phi_hbn * hbn["contraction_ppm"]
            + phi_aln * aln["contraction_ppm"]
            + phi_zrw * zrw["contraction_ppm"]
        ) * (1.0 - 0.18 * phi_total)

        synergy_boost = 1.0 + 2.4 * (phi_hbn * phi_aln) / (phi_total + 1e-6)
        k_eff = matrix["k_WmK"] * np.exp(
            (phi_hbn * 4.8 + phi_aln * 3.6 + phi_zrw * 1.1) * synergy_boost
        )

        log_er = (
            phi_mat * np.log(matrix["er"])
            + phi_hbn * np.log(hbn["er"])
            + phi_aln * np.log(aln["er"])
            + phi_zrw * np.log(zrw["er"])
        )
        er_eff = np.exp(log_er)

        phi_max = 0.60
        intrinsic_visc = 2.8 + 1.9 * (phi_hbn / (phi_total + 1e-6))
        viscosity_Pas = matrix["viscosity_Pas"] * (
            1.0 - (phi_total / phi_max)
        ) ** (-intrinsic_visc * phi_max)

        return contraction_ppm, k_eff, er_eff, viscosity_Pas

    in_hbn = np.random.uniform(0.02, 0.20, n_samples)
    in_aln = np.random.uniform(0.00, 0.12, n_samples)
    in_zrw = np.random.uniform(0.02, 0.18, n_samples)

    out_hbn = np.random.uniform(0.10, 0.38, n_samples)
    out_aln = np.random.uniform(0.02, 0.22, n_samples)
    out_zrw = np.random.uniform(0.00, 0.10, n_samples)

    w_inner = np.random.uniform(0.20, 0.80, n_samples)
    mesh_infil = np.random.uniform(0.05, 0.25, n_samples)

    valid_pack = ((in_hbn + in_aln + in_zrw) <= 0.50) & (
        (out_hbn + out_aln + out_zrw) <= 0.50
    )
    in_hbn, in_aln, in_zrw = in_hbn[valid_pack], in_aln[valid_pack], in_zrw[valid_pack]
    out_hbn, out_aln, out_zrw = (
        out_hbn[valid_pack],
        out_aln[valid_pack],
        out_zrw[valid_pack],
    )
    w_inner, mesh_infil = w_inner[valid_pack], mesh_infil[valid_pack]

    c_in, k_in, er_in, visc_in = eval_single_layer(in_hbn, in_aln, in_zrw)
    c_out, k_out, er_out, visc_out = eval_single_layer(out_hbn, out_aln, out_zrw)

    k_in_bridged = (1.0 - mesh_infil) * k_in + mesh_infil * k_out
    er_in_bridged = (1.0 - mesh_infil) * er_in + mesh_infil * er_out
    c_in_bridged = (1.0 - mesh_infil) * c_in + mesh_infil * c_out

    w_outer = 1.0 - w_inner
    graded_c = w_inner * c_in_bridged + w_outer * c_out
    graded_cte_err = np.abs(graded_c - target_contraction_ppm)
    graded_k = 1.0 / (w_inner / k_in_bridged + w_outer / k_out)
    graded_er = 1.0 / (w_inner / er_in_bridged + w_outer / er_out)
    graded_visc = np.maximum(visc_in, visc_out)
    graded_margin = (graded_k / matrix["k_WmK"]) * np.exp(
        -((graded_cte_err / 2500.0) ** 2)
    )

    visc_penalty = 1.0 / (1.0 + (graded_visc / visc_soft_scale_pas) ** 1.5)
    sweet_spot_score = graded_margin * visc_penalty

    unif_cte_err = np.abs(c_in - target_contraction_ppm)
    unif_margin = (k_in / matrix["k_WmK"]) * np.exp(-((unif_cte_err / 2500.0) ** 2))

    df = pd.DataFrame(
        {
            "w_inner": np.round(w_inner, 2),
            "mesh_infil": np.round(mesh_infil, 2),
            "in_hBN_%": np.round(in_hbn * 100, 1),
            "in_ZrW2O8_%": np.round(in_zrw * 100, 1),
            "out_hBN_%": np.round(out_hbn * 100, 1),
            "out_AlN_%": np.round(out_aln * 100, 1),
            "graded_cte_err_ppm": np.round(graded_cte_err, 1),
            "graded_k_WmK": np.round(graded_k, 3),
            "graded_er": np.round(graded_er, 3),
            "graded_visc_Pas": np.round(graded_visc, 2),
            "graded_margin": np.round(graded_margin, 2),
            "sweet_spot_score": np.round(sweet_spot_score, 3),
            "unif_margin": np.round(unif_margin, 2),
        }
    )

    feasible_strict = df[
        (df["graded_cte_err_ppm"] <= allowed_cte_mismatch_ppm)
        & (df["graded_er"] <= max_dielectric_er)
        & (df["graded_visc_Pas"] <= max_viscosity_pas)
    ]

    sweet_pool = df[
        (df["graded_cte_err_ppm"] <= sweet_max_cte_err_ppm)
        & (df["graded_er"] <= sweet_max_er)
    ].sort_values(by="sweet_spot_score", ascending=False)

    if len(sweet_pool) == 0:
        sweet_pool = df.sort_values(by="sweet_spot_score", ascending=False)

    print(
        f"Evaluated Pairs: {len(df)} | Strict Feasible: {len(feasible_strict)} | "
        f"Sweet-Spot Pool: {len(sweet_pool)}\n"
    )
    print("=== TOP 5 SWEET-SPOT CANDIDATES ===")
    print(sweet_pool.head(5).to_string(index=False))

    top_pick = sweet_pool.iloc[0]

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    sc1 = axes[0].scatter(
        df["graded_cte_err_ppm"],
        df["graded_k_WmK"],
        c=df["graded_visc_Pas"],
        cmap="viridis",
        alpha=0.35,
        s=12,
        vmin=0,
        vmax=20,
    )
    axes[0].axvline(
        sweet_max_cte_err_ppm,
        color="orange",
        linestyle="--",
        label=f"Sweet-Spot CTE Cap ({sweet_max_cte_err_ppm:.0f} ppm)",
    )
    axes[0].scatter(
        top_pick["graded_cte_err_ppm"],
        top_pick["graded_k_WmK"],
        color="red",
        s=140,
        marker="*",
        zorder=5,
        label="Top Sweet-Spot Pick",
    )
    axes[0].set_title("Heat Drain vs. CTE Mismatch (Colored by Viscosity)")
    axes[0].set_xlabel("Graded CTE Mismatch (ppm)")
    axes[0].set_ylabel("Effective Thermal Conductivity (W/m·K)")
    axes[0].legend()
    plt.colorbar(sc1, ax=axes[0], label="Graded Viscosity (Pa·s)")

    sc2 = axes[1].scatter(
        df["graded_visc_Pas"],
        df["sweet_spot_score"],
        c=df["graded_er"],
        cmap="coolwarm",
        alpha=0.35,
        s=12,
    )
    axes[1].axvline(
        max_viscosity_pas,
        color="red",
        linestyle="--",
        label=f"Strict VPI Limit ({max_viscosity_pas:.1f} Pa·s)",
    )
    axes[1].scatter(
        top_pick["graded_visc_Pas"],
        top_pick["sweet_spot_score"],
        color="red",
        s=140,
        marker="*",
        zorder=5,
        label="Top Sweet-Spot Pick",
    )
    axes[1].set_title("Sweet-Spot Score vs. Viscosity (Colored by Dielectric)")
    axes[1].set_xlabel("Graded Viscosity (Pa·s)")
    axes[1].set_ylabel("Sweet-Spot Score")
    axes[1].set_xlim(0, 25)
    axes[1].legend()
    plt.colorbar(sc2, ax=axes[1], label=r"Graded Dielectric ($\epsilon_r$)")

    plt.tight_layout()
    plt.show()

    return sweet_pool


if __name__ == "__main__":
    run_optimization()
