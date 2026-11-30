import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ==============================================================================
# REBCO Quench Mitigation, Surge Impedance & Hotspot Voltage Simulation
# Author: Abhishek Singh (https://orcid.org/0009-0004-6913-096X)
# ==============================================================================


def _simulate_single_case(
    k_eff: float,
    bypass_gain: float,
    cliq_active: bool,
    i_0: float,
    t_bath: float,
    t_cs: float,
    t_c: float,
    q_pulse_density: float,
    t_cliq_trig: float,
    tau_cliq_decay: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    r_norm_per_m = 0.035
    k_cu_cryo = 250.0

    tape_width = 4.0e-3
    tape_thick = 1.0e-4
    potting_thick = 1.5e-4
    hotspot_length = 5.0e-3
    rho_cp_tape = 1.8e5
    pulse_duration = 0.2e-3

    dt = 1.0e-6
    t_max = 15.0e-3
    time = np.arange(0, t_max, dt)

    h_transverse = k_eff / (potting_thick * tape_thick)
    h_longitudinal = k_cu_cryo / ((0.5 * hotspot_length) ** 2)
    g_cool = h_transverse + h_longitudinal

    temp = np.zeros_like(time)
    i_loc = np.zeros_like(time)
    v_hotspot = np.zeros_like(time)
    temp[0] = t_bath
    i_loc[0] = i_0
    v_hotspot[0] = 0.0

    for i in range(1, len(time)):
        t_now = time[i]
        t_prev = temp[i - 1]

        if cliq_active and t_now > t_cliq_trig:
            i_coil = i_0 * np.exp(-(t_now - t_cliq_trig) / tau_cliq_decay)
        else:
            i_coil = i_0

        q_dist = (q_pulse_density / pulse_duration) if t_now <= pulse_duration else 0.0

        if t_prev <= t_cs:
            f_share = 0.0
            shunt_frac = 0.0
        elif t_prev >= t_c:
            f_share = 1.0
            shunt_frac = bypass_gain
        else:
            frac = (t_prev - t_cs) / (t_c - t_cs)
            f_share = frac
            shunt_frac = bypass_gain * frac

        i_effective = i_coil * (1.0 - shunt_frac)
        i_loc[i] = i_effective

        # Instantaneous resistive voltage across the 5 mm hotspot (V)
        v_hotspot[i] = f_share * i_effective * r_norm_per_m * hotspot_length

        q_joule = (f_share * (i_effective**2) * r_norm_per_m) / (
            tape_width * tape_thick
        )
        q_drain = g_cool * (t_prev - t_bath)

        d_temp = ((q_dist + q_joule - q_drain) / rho_cp_tape) * dt
        temp[i] = max(t_bath, t_prev + d_temp)

    return time, temp, i_loc, v_hotspot


def sweep_cliq_trigger_times(
    delays_ms: list[float] | None = None,
    i_0: float = 800.0,
    bypass_gain: float = 0.35,
    k_eff: float = 1.645,
    t_bath: float = 20.0,
    t_cs: float = 34.0,
    t_c: float = 90.0,
    q_pulse_density: float = 6.5e6,
    tau_cliq_decay: float = 6.0e-3,
) -> pd.DataFrame:
    if delays_ms is None:
        delays_ms = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]

    sweep_rows = []
    traces = {}

    for delay_ms in delays_ms:
        t_trig_s = delay_ms * 1.0e-3
        time, temp, _, v_hotspot = _simulate_single_case(
            k_eff=k_eff,
            bypass_gain=bypass_gain,
            cliq_active=True,
            i_0=i_0,
            t_bath=t_bath,
            t_cs=t_cs,
            t_c=t_c,
            q_pulse_density=q_pulse_density,
            t_cliq_trig=t_trig_s,
            tau_cliq_decay=tau_cliq_decay,
        )
        traces[delay_ms] = (time, temp, v_hotspot)
        peak_t = float(np.max(temp))
        end_t = float(temp[-1])
        peak_v_mv = float(np.max(v_hotspot)) * 1.0e3
        recovered = end_t < 45.0

        sweep_rows.append(
            {
                "CLIQ Delay (ms)": round(delay_ms, 2),
                "Peak Temp (K)": round(peak_t, 2),
                "Temp @ 15ms (K)": round(end_t, 2),
                "Peak Hotspot V (mV)": round(peak_v_mv, 2),
                "Recovered?": "YES" if recovered else "NO (RUNAWAY)",
            }
        )

    sweep_df = pd.DataFrame(sweep_rows)
    print(
        f"=== CLIQ TRIGGER DELAY SWEEP ({i_0:.0f} A, {bypass_gain*100:.0f}% BYPASS, "
        f"k_eff={k_eff} W/m·K) ==="
    )
    print(sweep_df.to_string(index=False))

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))

    for delay_ms, (time, temp, _) in traces.items():
        axes[0].plot(
            time * 1e3,
            temp,
            label=f"Trigger {delay_ms:.1f} ms",
            linewidth=1.9,
        )
    axes[0].axhline(
        t_cs,
        color="royalblue",
        linestyle=":",
        linewidth=1.5,
        label=f"$T_{{cs}}={t_cs}$ K",
    )
    axes[0].set_title(f"Hotspot Temp Trajectories ({i_0:.0f} A)")
    axes[0].set_xlabel("Time After Disturbance (ms)")
    axes[0].set_ylabel("Hotspot Temperature (K)")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=7.5)

    for delay_ms, (time, _, v_hotspot) in traces.items():
        axes[1].plot(
            time * 1e3,
            v_hotspot * 1e3,
            label=f"Trigger {delay_ms:.1f} ms",
            linewidth=1.9,
        )
    axes[1].set_title("5 mm Hotspot Resistive Voltage (mV)")
    axes[1].set_xlabel("Time After Disturbance (ms)")
    axes[1].set_ylabel("Hotspot Voltage (mV)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=7.5)

    ax2_twin = axes[2].twinx()
    l1 = axes[2].plot(
        sweep_df["CLIQ Delay (ms)"],
        sweep_df["Peak Temp (K)"],
        marker="o",
        color="crimson",
        linewidth=2.0,
        label="Peak Temp (K)",
    )
    l2 = axes[2].plot(
        sweep_df["CLIQ Delay (ms)"],
        sweep_df["Temp @ 15ms (K)"],
        marker="s",
        color="seagreen",
        linewidth=2.0,
        label="Temp @ 15 ms (K)",
    )
    l3 = ax2_twin.plot(
        sweep_df["CLIQ Delay (ms)"],
        sweep_df["Peak Hotspot V (mV)"],
        marker="^",
        linestyle="--",
        color="darkviolet",
        linewidth=2.0,
        label="Peak Hotspot V (mV)",
    )
    axes[2].set_title("Peak Temp & Voltage vs. CLIQ Delay")
    axes[2].set_xlabel("CLIQ Trigger Delay (ms)")
    axes[2].set_ylabel("Temperature (K)")
    ax2_twin.set_ylabel("Peak Resistive Voltage (mV)", color="darkviolet")
    axes[2].grid(True, alpha=0.3)

    lines = l1 + l2 + l3
    labels = [line.get_label() for line in lines]
    axes[2].legend(lines, labels, fontsize=7.5, loc="upper left")

    plt.tight_layout()
    plt.show()

    return sweep_df


def run_mitigation_sim(
    i_0: float = 800.0,
    bypass_gain: float = 0.35,
    t_bath: float = 20.0,
    t_cs: float = 34.0,
    t_c: float = 90.0,
    q_pulse_density: float = 6.5e6,
    t_cliq_trig: float = 1.0e-3,
    tau_cliq_decay: float = 6.0e-3,
) -> pd.DataFrame:
    tape_width = 4.0e-3
    potting_thick = 1.5e-4

    eps_0 = 8.854e-12
    l_turn_per_m = 0.85e-6

    candidates_surge = [
        ("Unfilled Baseline", 3.100),
        ("Row 1 (w_in=0.79)", 4.045),
        ("Row 3 (w_in=0.26)", 4.131),
    ]
    surge_rows = []
    for label, er in candidates_surge:
        c_turn_pf_m = (eps_0 * er * tape_width / potting_thick) * 1e12
        z0_ohm = np.sqrt(l_turn_per_m / (c_turn_pf_m * 1e-12))
        f_res_mhz = (
            1.0 / (2.0 * np.pi * np.sqrt(l_turn_per_m * (c_turn_pf_m * 1e-12))) / 1e6
        )
        surge_rows.append(
            {
                "Formulation": label,
                "Dielectric er": er,
                "C_turn (pF/m)": round(c_turn_pf_m, 1),
                "Surge Z0 (Ohm)": round(z0_ohm, 2),
                "LC Freq (MHz)": round(f_res_mhz, 2),
            }
        )
    print("=== TURN-TO-TURN CAPACITIVE & SURGE IMPEDANCE SUMMARY ===")
    print(pd.DataFrame(surge_rows).to_string(index=False))
    print()

    cases = [
        (
            "Row 3 Only (No Bypass, No CLIQ)",
            {"k_eff": 1.645, "bypass_gain": 0.0, "cliq_active": False, "color": "crimson", "ls": "--"},
        ),
        (
            f"Row 3 + {bypass_gain*100:.0f}% Radial Bypass",
            {"k_eff": 1.645, "bypass_gain": bypass_gain, "cliq_active": False, "color": "darkorange", "ls": "-."},
        ),
        (
            f"Row 3 + {bypass_gain*100:.0f}% Bypass + Fast CLIQ ({t_cliq_trig*1e3:.1f} ms)",
            {"k_eff": 1.645, "bypass_gain": bypass_gain, "cliq_active": True, "color": "seagreen", "ls": "-"},
        ),
    ]

    results_rows = []
    traces_t = {}
    traces_i = {}
    time_ref = None

    for label, cfg in cases:
        time, temp, i_loc, v_hotspot = _simulate_single_case(
            k_eff=cfg["k_eff"],
            bypass_gain=cfg["bypass_gain"],
            cliq_active=cfg["cliq_active"],
            i_0=i_0,
            t_bath=t_bath,
            t_cs=t_cs,
            t_c=t_c,
            q_pulse_density=q_pulse_density,
            t_cliq_trig=t_cliq_trig,
            tau_cliq_decay=tau_cliq_decay,
        )
        time_ref = time
        traces_t[label] = temp
        traces_i[label] = i_loc

        peak_t = float(np.max(temp))
        end_t = float(temp[-1])
        peak_v_mv = float(np.max(v_hotspot)) * 1.0e3

        results_rows.append(
            {
                "Mitigation Configuration": label,
                "Peak Temp (K)": round(peak_t, 2),
                "Temp @ 15ms (K)": round(end_t, 2),
                "Peak Hotspot V (mV)": round(peak_v_mv, 2),
                "Status": "MITIGATED / RECOVERING"
                if end_t < 45.0
                else "THERMAL RUNAWAY",
            }
        )

    res_df = pd.DataFrame(results_rows)
    print(
        f"=== {i_0:.0f} A & {bypass_gain*100:.0f}% BYPASS MITIGATION RESULTS "
        f"(CLIQ @ {t_cliq_trig*1e3:.1f} ms) ==="
    )
    print(res_df.to_string(index=False))
    print()

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    for label, temp in traces_t.items():
        cfg = dict(cases)[label]
        axes[0].plot(
            time_ref * 1e3,
            temp,
            label=label,
            color=cfg["color"],
            linestyle=cfg["ls"],
            linewidth=2.2,
        )
    axes[0].axhline(
        t_cs,
        color="royalblue",
        linestyle=":",
        linewidth=1.6,
        label=f"Current-Sharing Limit ($T_{{cs}}={t_cs}$ K)",
    )
    axes[0].axvline(
        t_cliq_trig * 1e3,
        color="purple",
        linestyle=":",
        linewidth=1.4,
        label=f"CLIQ Trigger ({t_cliq_trig*1e3:.1f} ms)",
    )
    axes[0].set_title(
        f"Hotspot Temperature at {i_0:.0f} A ({bypass_gain*100:.0f}% Radial Bypass)"
    )
    axes[0].set_xlabel("Time After Disturbance (ms)")
    axes[0].set_ylabel("Hotspot Temperature (K)")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=8.5)

    for label, i_arr in traces_i.items():
        cfg = dict(cases)[label]
        axes[1].plot(
            time_ref * 1e3,
            i_arr,
            label=label,
            color=cfg["color"],
            linestyle=cfg["ls"],
            linewidth=2.2,
        )
    axes[1].set_title("Effective Local Current Through Hotspot")
    axes[1].set_xlabel("Time After Disturbance (ms)")
    axes[1].set_ylabel("Local Current (A)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8.5)

    plt.tight_layout()
    plt.show()

    return res_df


if __name__ == "__main__":
    run_mitigation_sim()
    sweep_cliq_trigger_times()
