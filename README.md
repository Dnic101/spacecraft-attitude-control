# Spacecraft Attitude Control

[![Verify](https://github.com/Dnic101/spacecraft-attitude-control/actions/workflows/verify.yml/badge.svg)](https://github.com/Dnic101/spacecraft-attitude-control/actions/workflows/verify.yml)

3-axis gravity-gradient spacecraft attitude dynamics, Simulink modeling, and PD control design for a rigid satellite in a 500 km circular low Earth orbit, with an independent headless Python verification mirror.

## Problem & Model Summary

A rigid spacecraft with principal moments of inertia `I_roll = 150 kg*m^2`, `I_pitch = 200 kg*m^2`, and `I_yaw = 100 kg*m^2` orbits Earth at `h = 500 km` (`n = 1.1068e-3 rad/s`, orbital period `94.62 min`). Because `I_pitch > I_roll > I_yaw`, the nadir-pointing LVLH equilibrium is passively gravity-gradient stable in pitch and roll-yaw, but open-loop attitude excursions under external torque impulses reach `10.4 deg` (roll), `14.9 deg` (pitch), and `35.9 deg` (yaw).

A three-axis PD controller is designed by pole placement (`wn = 0.20 rad/s`, `zeta = 1.30`) to suppress external torque disturbances by more than 99% while keeping step overshoot under 10% despite the PD numerator zero.

### Frame & Angle Conventions
- Reference frame: Local-Vertical Local-Horizontal (LVLH) with body axes aligned at equilibrium.
- Euler angles (3-2-1 sequence): `psi` = roll about body `x`, `theta` = pitch about body `y`, `phi` = yaw about body `z`.
- Units: SI throughout (`m, s, kg, kg*m^2, rad, N*m`).

## Repository Structure

- `matlab/part1_dynamics/`: Gravity-gradient equilibrium verification, linearized equations, and independent Jacobian check.
- `matlab/part2_simulink/`: Open-loop and closed-loop Simulink model generator and disturbance response scripts.
- `matlab/part3_pd_control/`: Single-source parameter block (`partIII_params.m`), PD gain synthesis, root locus sweeps, closed-loop transfer functions, and `gravity_gradient_pd_model.slx`.
- `python/verify_attitude_control.py`: Independent NumPy/SciPy verification mirror and headless figure generator (no MATLAB license required).
- `figures/`: Generated high-DPI plots.

## Headless Run Commands

### Python Verification & Figure Generation
```bash
python3 python/verify_attitude_control.py
```

### MATLAB / Simulink Batch Run
```bash
cd matlab/part3_pd_control
matlab -batch "run_partIII"
```

## Verification Summary

| Check | Roll (`psi`) | Pitch (`theta`) | Yaw (`phi`) |
|---|---|---|---|
| Design PD gains `(kp, kd)` | `(6.0, 78.0)` | `(8.0, 104.0)` | `(4.0, 52.0)` |
| Closed-loop rise time (10% to 90%) | `3.16 s` | `3.16 s` | `3.16 s` |
| Closed-loop 2% settling time | `28.17 s` | `28.20 s` | `28.20 s` |
| Step overshoot (with PD zero) | `9.37%` | `9.37%` | `9.37%` |
| Open-loop disturbance peak (0.05 N*m*s) | `10.40 deg` | `14.94 deg` | `35.93 deg` |
| Closed-loop disturbance peak | `0.0292 deg` | `0.0219 deg` | `0.0438 deg` |
| Peak attenuation factor | `356x` | `682x` | `819x` |
| Nonlinear vs linear max diff (from 10/-8/12 deg) | `0.108 deg` | `0.156 deg` | `0.103 deg` |

## Figures

### Root Locus Sweeps
![Closed-Loop PD Root Locus Sweeps](figures/root_locus.png)

### Closed-Loop Step Response & Roll-Yaw Cross-Coupling
![Closed-Loop Step Response](figures/step_response.png)

### External Torque Disturbance Rejection
![Disturbance Rejection](figures/disturbance_rejection.png)

### Full Nonlinear Euler + Gravity-Gradient vs Linearized Model
![Nonlinear vs Linear Comparison](figures/nonlinear_vs_linear.png)

## License

MIT License. See [LICENSE](LICENSE).
