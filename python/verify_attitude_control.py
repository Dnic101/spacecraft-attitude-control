#!/usr/bin/env python3
"""Headless Python verification and figure generator for 3-axis gravity-gradient
spacecraft attitude dynamics and PD control (500 km circular LEO).

Author: Dominic J. D'Aquin
Uses only NumPy, SciPy, and Matplotlib (no MATLAB/Simulink required).
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, signal

# ---------------------------------------------------------------------------
# Spacecraft and Orbit Parameters (SI units)
# ---------------------------------------------------------------------------
MU_E = 3.986004418e14      # Earth gravitational parameter [m^3/s^2]
R_E = 6378.137e3           # Earth equatorial radius [m]
ALT = 500e3                # Circular orbit altitude [m]
R_ORBIT = R_E + ALT
N_ORB = np.sqrt(MU_E / R_ORBIT**3)   # Mean motion [rad/s]
T_ORBIT = 2.0 * np.pi / N_ORB        # Orbital period [s]

# Principal moments of inertia [kg*m^2] (roll=x, pitch=y, yaw=z)
I_R, I_P, I_Y = 150.0, 200.0, 100.0

# Linearized gravity-gradient constants
K1 = 4.0 * (I_P - I_Y) * N_ORB**2 / I_R
K2 = (I_R - I_P + I_Y) * N_ORB / I_R
K3 = 3.0 * (I_R - I_Y) * N_ORB**2 / I_P
K4 = (I_P - I_R) * N_ORB**2 / I_Y
K5 = (I_P - I_R - I_Y) * N_ORB / I_Y

# PD controller pole-placement targets
WN = 0.20      # [rad/s]
ZETA = 1.30    # [-] overdamped to offset PD numerator zero overshoot
KP_R, KD_R = I_R * WN**2, 2.0 * ZETA * WN * I_R   # 6.0, 78.0
KP_P, KD_P = I_P * WN**2, 2.0 * ZETA * WN * I_P   # 8.0, 104.0
KP_Y, KD_Y = I_Y * WN**2, 2.0 * ZETA * WN * I_Y   # 4.0, 52.0

NF = 1000.0    # Derivative filter pole [rad/s]
D_AMP = 0.5    # Disturbance torque pulse amplitude [N*m]
T_UP, T_DOWN = 1.0, 1.1  # Pulse window [s] (impulse = 0.05 N*m*s)


def roll_yaw_char_poly(kpr: float, kdr: float, kpy: float, kdy: float) -> np.ndarray:
    """Closed-loop 4th-order roll-yaw characteristic polynomial."""
    p_roll = np.array([I_R, kdr, I_R * K1 + kpr], dtype=float)
    p_yaw = np.array([I_Y, kdy, I_Y * K4 + kpy], dtype=float)
    prod = np.polymul(p_roll, p_yaw)
    coupling = np.array([0.0, 0.0, -I_R * I_Y * K2 * K5, 0.0, 0.0])
    return np.polyadd(prod, coupling)


def build_roll_yaw_ss(nf: float = NF, kpr: float = KP_R, kdr: float = KD_R,
                      kpy: float = KP_Y, kdy: float = KD_Y):
    """Coupled roll-yaw state-space with filtered PD derivative."""
    # States: [psi, dpsi, phi, dphi, xf_r, xf_y]
    # Inputs: [ref_psi, ref_phi, d_roll, d_yaw]
    A = np.zeros((6, 6))
    B = np.zeros((6, 4))
    C = np.zeros((2, 6))
    gr = kpr + kdr * nf
    gy = kpy + kdy * nf
    A[0, 1] = 1.0
    A[1, 0] = -gr / I_R - K1
    A[1, 3] = -K2
    A[1, 4] = -kdr * nf / I_R
    B[1, 0] = gr / I_R
    B[1, 2] = 1.0 / I_R

    A[2, 3] = 1.0
    A[3, 2] = -gy / I_Y - K4
    A[3, 1] = -K5
    A[3, 5] = -kdy * nf / I_Y
    B[3, 1] = gy / I_Y
    B[3, 3] = 1.0 / I_Y

    A[4, 0] = -nf
    A[4, 4] = -nf
    B[4, 0] = nf
    A[5, 2] = -nf
    A[5, 5] = -nf
    B[5, 1] = nf

    C[0, 0] = 1.0
    C[1, 2] = 1.0
    return A, B, C


def build_pitch_ss(nf: float = NF, kpp: float = KP_P, kdp: float = KD_P):
    """Decoupled pitch state-space with filtered PD derivative."""
    # States: [theta, dtheta, xf_p]; Inputs: [ref_theta, d_pitch]
    gp = kpp + kdp * nf
    A = np.array([
        [0.0, 1.0, 0.0],
        [-gp / I_P - K3, 0.0, -kdp * nf / I_P],
        [-nf, 0.0, -nf],
    ])
    B = np.array([
        [0.0, 0.0],
        [gp / I_P, 1.0 / I_P],
        [nf, 0.0],
    ])
    C = np.array([[1.0, 0.0, 0.0]])
    return A, B, C


def step_metrics(t: np.ndarray, y: np.ndarray, y_final: float = 1.0) -> dict:
    i10 = int(np.argmax(y >= 0.1 * y_final))
    i90 = int(np.argmax(y >= 0.9 * y_final))
    tr = float(t[i90] - t[i10])
    out = np.where(np.abs(y - y_final) > 0.02 * abs(y_final))[0]
    ts = float(t[out[-1] + 1]) if len(out) and out[-1] + 1 < len(t) else 0.0
    pk = float(np.max(y))
    return {
        "rise_time_s": round(tr, 3),
        "settling_time_2pct_s": round(ts, 3),
        "overshoot_pct": round((pk / y_final - 1.0) * 100.0, 3),
        "peak_time_s": round(float(t[int(np.argmax(y))]), 3),
        "steady_state_err": float(abs(y_final - y[-1])),
    }


def pulse(t: np.ndarray) -> np.ndarray:
    return D_AMP * ((t >= T_UP) & (t < T_DOWN)).astype(float)


def euler_321_to_dcm(psi: float, theta: float, phi: float) -> np.ndarray:
    """LVLH-to-body DCM for small/moderate 3-2-1 yaw(phi)-pitch(theta)-roll(psi)."""
    c1, s1 = np.cos(phi), np.sin(phi)
    c2, s2 = np.cos(theta), np.sin(theta)
    c3, s3 = np.cos(psi), np.sin(psi)
    Rz = np.array([[c1, s1, 0.0], [-s1, c1, 0.0], [0.0, 0.0, 1.0]])
    Ry = np.array([[c2, 0.0, -s2], [0.0, 1.0, 0.0], [s2, 0.0, c2]])
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, c3, s3], [0.0, -s3, c3]])
    return Rx @ Ry @ Rz


def simulate_nonlinear_closed_loop(t_span, y0_angles_deg, t_eval):
    """Full nonlinear 3-axis Euler + gravity-gradient + PD control ODE."""
    I_vec = np.array([I_R, I_P, I_Y])
    Kp = np.array([KP_R, KP_P, KP_Y])
    Kd = np.array([KD_R, KD_P, KD_Y])

    psi0, th0, phi0 = np.deg2rad(y0_angles_deg)
    # Initial body rate equals orbital LVLH rate rotated into body frame (zero relative rate)
    C0 = euler_321_to_dcm(psi0, th0, phi0)
    w0 = C0 @ np.array([0.0, -N_ORB, 0.0])
    state0 = np.concatenate(([psi0, th0, phi0], w0))

    def rhs(t, s):
        psi, th, phi, wx, wy, wz = s
        C = euler_321_to_dcm(psi, th, phi)
        # Relative angular velocity w_rel = w_body - C * w_lvlh
        w_lvlh_b = C @ np.array([0.0, -N_ORB, 0.0])
        w_rel = np.array([wx, wy, wz]) - w_lvlh_b

        # Exact 3-2-1 kinematic rates
        ct, st = np.cos(th), np.sin(th)
        cp, sp = np.cos(psi), np.sin(psi)
        dpsi = w_rel[0] + (w_rel[1] * sp + w_rel[2] * cp) * np.tan(th)
        dth = w_rel[1] * cp - w_rel[2] * sp
        dphi = (w_rel[1] * sp + w_rel[2] * cp) / ct

        # Gravity-gradient torque: 3 * n^2 * (c3 x I c3), c3 = nadir unit vector in body frame
        c3 = C[:, 2]
        tau_gg = 3.0 * N_ORB**2 * np.cross(c3, I_vec * c3)

        # PD regulation to zero LVLH attitude
        ang = np.array([psi, th, phi])
        ang_dot = np.array([dpsi, dth, dphi])
        tau_ctrl = -Kp * ang - Kd * ang_dot

        w = np.array([wx, wy, wz])
        dw = (tau_gg + tau_ctrl - np.cross(w, I_vec * w)) / I_vec
        return np.array([dpsi, dth, dphi, dw[0], dw[1], dw[2]])

    sol = integrate.solve_ivp(rhs, t_span, state0, t_eval=t_eval, method="RK45",
                              rtol=1e-9, atol=1e-11)
    return sol.t, np.rad2deg(sol.y[:3].T)


def simulate_linear_ic(y0_angles_deg, t_eval):
    """Linearized closed-loop regulation from initial attitude offset."""
    psi0, th0, phi0 = np.deg2rad(y0_angles_deg)
    A_ry = np.array([
        [0.0, 1.0, 0.0, 0.0],
        [-(KP_R / I_R + K1), -KD_R / I_R, 0.0, -K2],
        [0.0, 0.0, 0.0, 1.0],
        [0.0, -K5, -(KP_Y / I_Y + K4), -KD_Y / I_Y],
    ])
    A_p = np.array([
        [0.0, 1.0],
        [-(KP_P / I_P + K3), -KD_P / I_P],
    ])
    sol_ry = integrate.solve_ivp(lambda t, x: A_ry @ x, (t_eval[0], t_eval[-1]),
                                 [psi0, 0.0, phi0, 0.0], t_eval=t_eval, rtol=1e-9, atol=1e-11)
    sol_p = integrate.solve_ivp(lambda t, x: A_p @ x, (t_eval[0], t_eval[-1]),
                                [th0, 0.0], t_eval=t_eval, rtol=1e-9, atol=1e-11)
    return np.rad2deg(np.column_stack([sol_ry.y[0], sol_p.y[0], sol_ry.y[2]]))


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    fig_dir = repo_root / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.size": 10,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "lines.linewidth": 1.8,
    })

    # 1. Open-loop & closed-loop pole verification
    ol_ry_poles = np.roots([1.0, 0.0, K1 + K4 - K2 * K5, 0.0, K1 * K4])
    ol_p_poles = np.roots([1.0, 0.0, K3])
    cl_ry_poles = np.roots(roll_yaw_char_poly(KP_R, KD_R, KP_Y, KD_Y))
    cl_p_poles = np.roots([I_P, KD_P, I_P * K3 + KP_P])

    assert np.all(cl_ry_poles.real < -0.05), "Roll-yaw closed-loop poles must be strictly LHP"
    assert np.all(cl_p_poles.real < -0.05), "Pitch closed-loop poles must be strictly LHP"

    # -----------------------------------------------------------------------
    # Figure 1: Root Locus Panel (sweeping kp and kd on roll, pitch, yaw)
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2), dpi=220)
    sweeps = [
        ("Roll-Yaw Sweep (k_pr, k_dr)", "roll"),
        ("Pitch Sweep (k_pp, k_dp)", "pitch"),
        ("Roll-Yaw Sweep (k_py, k_dy)", "yaw"),
    ]
    for ax, (title, axis_name) in zip(axes, sweeps):
        ks = np.linspace(0.0, 2.5, 250)
        if axis_name == "pitch":
            r_kp = np.array([np.roots([I_P, KD_P, I_P * K3 + f * KP_P]) for f in ks])
            r_kd = np.array([np.roots([I_P, f * KD_P, I_P * K3 + KP_P]) for f in ks])
            des = cl_p_poles
        elif axis_name == "roll":
            r_kp = np.array([np.roots(roll_yaw_char_poly(f * KP_R, KD_R, KP_Y, KD_Y)) for f in ks])
            r_kd = np.array([np.roots(roll_yaw_char_poly(KP_R, f * KD_R, KP_Y, KD_Y)) for f in ks])
            des = cl_ry_poles
        else:
            r_kp = np.array([np.roots(roll_yaw_char_poly(KP_R, KD_R, f * KP_Y, KD_Y)) for f in ks])
            r_kd = np.array([np.roots(roll_yaw_char_poly(KP_R, KD_R, KP_Y, f * KD_Y)) for f in ks])
            des = cl_ry_poles

        ax.scatter(r_kp.real.ravel(), r_kp.imag.ravel(), s=5, color="#2563eb", alpha=0.55, label="k_p sweep (0..2.5x)")
        ax.scatter(r_kd.real.ravel(), r_kd.imag.ravel(), s=5, color="#dc2626", alpha=0.55, label="k_d sweep (0..2.5x)")
        ax.scatter(des.real, des.imag, s=65, marker="*", color="#0f172a", zorder=6, label="Design gains")
        ax.axvline(0.0, color="#64748b", linestyle="--", lw=1.0)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Real Axis [1/s]")
        ax.set_ylabel("Imaginary Axis [1/s]")
        ax.set_xlim(-1.1, 0.08)
        ax.set_ylim(-0.35, 0.35)
        ax.legend(fontsize=8, loc="upper left")

    fig.suptitle("Closed-Loop PD Root Locus Sweeps (500 km Circular LEO)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(fig_dir / "root_locus.png", dpi=220)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 2: Closed-Loop 3-Axis Unit Step Responses
    # -----------------------------------------------------------------------
    t_step = np.linspace(0.0, 60.0, 6001)
    A_ry, B_ry, C_ry = build_roll_yaw_ss()
    A_p, B_p, C_p = build_pitch_ss()

    u_r = np.zeros((len(t_step), 4)); u_r[:, 0] = 1.0
    _, y_r, _ = signal.lsim((A_ry, B_ry, C_ry, np.zeros((2, 4))), u_r, t_step)

    u_y = np.zeros((len(t_step), 4)); u_y[:, 1] = 1.0
    _, y_y, _ = signal.lsim((A_ry, B_ry, C_ry, np.zeros((2, 4))), u_y, t_step)

    u_p = np.zeros((len(t_step), 2)); u_p[:, 0] = 1.0
    _, y_p, _ = signal.lsim((A_p, B_p, C_p, np.zeros((1, 2))), u_p, t_step)
    y_p = y_p.squeeze()

    m_roll = step_metrics(t_step, y_r[:, 0], 1.0)
    m_pitch = step_metrics(t_step, y_p, 1.0)
    m_yaw = step_metrics(t_step, y_y[:, 1], 1.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.3), dpi=220)
    ax1.plot(t_step, y_r[:, 0], color="#2563eb", label=f"Roll psi (Mp={m_roll['overshoot_pct']:.2f}%, ts={m_roll['settling_time_2pct_s']:.1f}s)")
    ax1.plot(t_step, y_p, color="#16a34a", linestyle="--", label=f"Pitch theta (Mp={m_pitch['overshoot_pct']:.2f}%, ts={m_pitch['settling_time_2pct_s']:.1f}s)")
    ax1.plot(t_step, y_y[:, 1], color="#dc2626", linestyle=":", label=f"Yaw phi (Mp={m_yaw['overshoot_pct']:.2f}%, ts={m_yaw['settling_time_2pct_s']:.1f}s)")
    ax1.axhline(1.0, color="#64748b", lw=1.0, linestyle="-.")
    ax1.axhspan(0.98, 1.02, color="#94a3b8", alpha=0.15, label="2% settling band")
    ax1.set_title("Direct-Axis Unit Step Responses", fontweight="bold")
    ax1.set_xlabel("Time [s]")
    ax1.set_ylabel("Normalized Attitude Response [-]")
    ax1.set_ylim(0.0, 1.12)
    ax1.legend(fontsize=8.5, loc="lower right")

    ax2.plot(t_step, y_r[:, 1] * 1e4, color="#2563eb", label="Roll step -> Yaw coupling (x10^4)")
    ax2.plot(t_step, y_y[:, 0] * 1e4, color="#dc2626", linestyle="--", label="Yaw step -> Roll coupling (x10^4)")
    ax2.set_title("Roll-Yaw Gyroscopic Cross-Coupling", fontweight="bold")
    ax2.set_xlabel("Time [s]")
    ax2.set_ylabel("Cross-Axis Deflection [1e-4 rad]")
    ax2.legend(fontsize=8.5)

    fig.suptitle("Closed-Loop PD Step Tracking Performance (wn = 0.20 rad/s, zeta = 1.30)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(fig_dir / "step_response.png", dpi=220)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 3: Disturbance Rejection (0.5 N*m x 0.1 s Torque Pulse)
    # -----------------------------------------------------------------------
    t_dist = np.linspace(0.0, 60.0, 60001)
    p_sig = pulse(t_dist)

    u_dr = np.zeros((len(t_dist), 4)); u_dr[:, 2] = p_sig
    _, yd_r, _ = signal.lsim((A_ry, B_ry, C_ry, np.zeros((2, 4))), u_dr, t_dist, interp=False)
    yd_r_deg = np.rad2deg(yd_r[:, 0])

    u_dy = np.zeros((len(t_dist), 4)); u_dy[:, 3] = p_sig
    _, yd_y, _ = signal.lsim((A_ry, B_ry, C_ry, np.zeros((2, 4))), u_dy, t_dist, interp=False)
    yd_y_deg = np.rad2deg(yd_y[:, 1])

    u_dp = np.zeros((len(t_dist), 2)); u_dp[:, 1] = p_sig
    _, yd_p, _ = signal.lsim((A_p, B_p, C_p, np.zeros((1, 2))), u_dp, t_dist, interp=False)
    yd_p_deg = np.rad2deg(yd_p.squeeze())

    ol_peaks = {"roll": 10.4013, "pitch": 14.9441, "yaw": 35.9250}
    cl_peaks = {
        "roll": float(np.max(np.abs(yd_r_deg))),
        "pitch": float(np.max(np.abs(yd_p_deg))),
        "yaw": float(np.max(np.abs(yd_y_deg))),
    }

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.3), dpi=220)
    ax1.plot(t_dist, yd_r_deg, color="#2563eb", label=f"Roll peak = {cl_peaks['roll']:.4f} deg")
    ax1.plot(t_dist, yd_p_deg, color="#16a34a", label=f"Pitch peak = {cl_peaks['pitch']:.4f} deg")
    ax1.plot(t_dist, yd_y_deg, color="#dc2626", label=f"Yaw peak = {cl_peaks['yaw']:.4f} deg")
    ax1.axvspan(T_UP, T_DOWN, color="#f59e0b", alpha=0.35, label="0.5 N*m pulse (0.1 s)")
    ax1.set_title("Closed-Loop Disturbance Time History", fontweight="bold")
    ax1.set_xlabel("Time [s]")
    ax1.set_ylabel("Attitude Excursion [deg]")
    ax1.legend(fontsize=8.5)

    axes_lbl = ["Roll", "Pitch", "Yaw"]
    x_pos = np.arange(3)
    ol_vals = [ol_peaks["roll"], ol_peaks["pitch"], ol_peaks["yaw"]]
    cl_vals = [cl_peaks["roll"], cl_peaks["pitch"], cl_peaks["yaw"]]
    ax2.bar(x_pos - 0.18, ol_vals, width=0.35, color="#94a3b8", label="Open-Loop GG Peak [deg]")
    ax2.bar(x_pos + 0.18, cl_vals, width=0.35, color="#2563eb", label="Closed-Loop PD Peak [deg]")
    ax2.set_yscale("log")
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(axes_lbl)
    ax2.set_ylabel("Peak Attitude Excursion [deg] (log scale)")
    ax2.set_title("Disturbance Attenuation (>99% Peak Reduction)", fontweight="bold")
    for i, (ov, cv) in enumerate(zip(ol_vals, cl_vals)):
        ax2.text(i + 0.18, cv * 1.35, f"{ov/cv:.0f}x", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#1e3a8a")
    ax2.legend(fontsize=8.5)

    fig.suptitle("External Impulse Disturbance Rejection (0.05 N*m*s Torque Pulse)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(fig_dir / "disturbance_rejection.png", dpi=220)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 4: Nonlinear 3-Axis Euler vs Linearized State-Space Comparison
    # -----------------------------------------------------------------------
    t_nl = np.linspace(0.0, 50.0, 2001)
    ic_deg = (10.0, -8.0, 12.0)
    _, y_nl = simulate_nonlinear_closed_loop((0.0, 50.0), ic_deg, t_nl)
    y_lin = simulate_linear_ic(ic_deg, t_nl)
    err_deg = y_nl - y_lin

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.3), dpi=220)
    colors = ["#2563eb", "#16a34a", "#dc2626"]
    names = ["Roll (psi)", "Pitch (theta)", "Yaw (phi)"]
    for idx, (col, nm) in enumerate(zip(colors, names)):
        ax1.plot(t_nl, y_nl[:, idx], color=col, label=f"{nm} Nonlinear")
        ax1.plot(t_nl, y_lin[:, idx], color=col, linestyle="--", alpha=0.75, label=f"{nm} Linear")
        ax2.plot(t_nl, err_deg[:, idx], color=col, label=f"{nm} (max |err|={np.max(np.abs(err_deg[:, idx])):.3f} deg)")

    ax1.set_title("Detumble / Regulation from (10, -8, 12) deg", fontweight="bold")
    ax1.set_xlabel("Time [s]")
    ax1.set_ylabel("Attitude Angle [deg]")
    ax1.legend(fontsize=7.5, ncol=2)

    ax2.set_title("Nonlinear Minus Linearized Attitude Difference", fontweight="bold")
    ax2.set_xlabel("Time [s]")
    ax2.set_ylabel("Difference [deg]")
    ax2.legend(fontsize=8.5)

    fig.suptitle("Full Nonlinear 3-Axis Euler + Gravity-Gradient vs Linearized Model", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(fig_dir / "nonlinear_vs_linear.png", dpi=220)
    plt.close(fig)

    summary = {
        "orbit_period_min": round(T_ORBIT / 60.0, 4),
        "mean_motion_rad_s": float(N_ORB),
        "cl_roll_yaw_max_real_pole": round(float(np.max(cl_ry_poles.real)), 6),
        "cl_pitch_max_real_pole": round(float(np.max(cl_p_poles.real)), 6),
        "step_metrics": {"roll": m_roll, "pitch": m_pitch, "yaw": m_yaw},
        "disturbance_peaks_deg": cl_peaks,
        "disturbance_attenuation_factor": {k: round(ol_peaks[k] / cl_peaks[k], 1) for k in ol_peaks},
        "nonlinear_vs_linear_max_err_deg": {
            "roll": round(float(np.max(np.abs(err_deg[:, 0]))), 4),
            "pitch": round(float(np.max(np.abs(err_deg[:, 1]))), 4),
            "yaw": round(float(np.max(np.abs(err_deg[:, 2]))), 4),
        },
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
