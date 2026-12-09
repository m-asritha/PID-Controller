# PID Controller Tuning with PSO and Differential Evolution

This project compares three ways to tune a PID controller for a second-order plant:

- MATLAB's built-in `pidtune`
- Particle Swarm Optimization (PSO)
- Differential Evolution (DE), using the `DE/best/1/bin` strategy

The plant used in each script is

\[
G(s) = \frac{4}{s^2 + 2s + 4}
\]

The optimization scripts search for proportional, integral, and derivative gains (`Kp`, `Ki`, `Kd`) and evaluate the unity-feedback unit-step response. Their objective combines integrated absolute error (IAE), rise time, overshoot area, and settling time, with stability checks and bounded gain ranges.

## Requirements

- MATLAB
- Control System Toolbox (for transfer functions, PID models, feedback, step responses, stability checks, and `pidtune`)

The PSO and DE algorithms are implemented in the project scripts and do not require separate optimization toolboxes.

## Run the project

Open the project folder in MATLAB, then run one script at a time from the Current Folder or the Command Window:

```matlab
Normal_Pid
PSO_PID_Tuning
DE_PID_Tuning
```

Each script prints the PID gains and response metrics in the Command Window, then opens plots. The PSO and DE scripts use `rng(1)` for repeatable randomized searches. Their defaults use a population/swarm size of 30 and 100 iterations/generations; these settings and the gain bounds and objective weights can be edited near the top of each file.

## Files

| File | Description |
| --- | --- |
| `Normal_Pid.m` | Tunes a PID controller with MATLAB's `pidtune` and reports rise time, settling time, and overshoot. |
| `PSO_PID_Tuning.m` | Tunes PID gains with a global-best particle swarm, reports IAE and step-response metrics, and plots response and convergence. |
| `DE_PID_Tuning.m` | Tunes PID gains with Differential Evolution (`DE/best/1/bin`), reports IAE and step-response metrics, and plots response and convergence. |
| `OUTPUT_PHOTOS/` | Saved output plots, if included in the checkout. |
| `128179033_Report.pdf` | Project report, if included in the checkout. |
| `PID_Tuning_ppt_final_.pptx` | Project presentation, if included in the checkout. |

## Optimization objective

The PSO and DE scripts use the same weighted cost function. Unstable or invalid closed-loop responses receive a large penalty. For valid responses, the cost is the weighted sum of normalized IAE, rise time, positive overshoot area, and settling time. The weights and reference scales are defined in the scripts, so the tuning priorities can be adjusted there.

## Notes

- The optimizer gain bounds are `Kp` and `Ki` from 0.1 to 10, and `Kd` from 0 to 2.
- Each optimizer evaluates a 20-second response with 2,001 time samples.
- The scripts use ideal PID controllers (`pid(Kp, Ki, Kd)`) and unity feedback.
- Run the MATLAB scripts from the project folder so MATLAB can find all project files.
