"""Post-release local-HK and perfusion-delay alternatives.

The delay is estimated only from the representative cytosolic glucose
trace. No ATP samples select kinetic parameters. This is development after
release and has no independent validation.
"""
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

from runs.hela.energetics import (
    EnergyState, channel_energy_derivative, channel_energy_fluxes,
    make_channel_energy_model, sensor_readouts,
)
from .energetics_release import DATA, OUT, first_decline, read, write


def solve(model, times):
    b = model.base
    def rhs(t, y):
        s = EnergyState.from_vector(y)
        f = channel_energy_fluxes(s, model, 0., b.carbon.glut1_reference,
                                  b.carbon.ldha_reference)
        return channel_energy_derivative(s, f)
    result = solve_ivp(rhs, (0., float(times[-1])), b.initial.vector(),
                       t_eval=times, method="BDF", rtol=1e-9, atol=1e-11,
                       max_step=2.)
    if not result.success:
        raise RuntimeError(result.message)
    return np.array([sensor_readouts(EnergyState.from_vector(y), b) for y in result.y.T])


def main():
    obs = read(DATA / "depaoli_fig2e.csv")
    t = np.array([float(r["time_after_switch_s"]) for r in obs])
    y = np.array([float(r["mito_atp_ratio"]) for r in obs])
    g = np.array([float(r["cyt_glucose_ratio"]) if r["cyt_glucose_ratio"] else np.nan
                  for r in obs])
    grid = np.arange(0., 601., .5)
    models = {}
    curves = {}
    for fraction in (0., .25, .5, .75, 1.):
        model = make_channel_energy_model(matrix_hk_fraction=fraction)
        models[fraction] = model
        curves[fraction] = solve(model, grid)
    # Fit only the glucose trace to a nonnegative delay between the schematic
    # buffer switch and the cell exposure. This combines unknown flow transit
    # and any mismatch in glucose kinetics. No ATP data enter this estimate.
    keep = np.isfinite(g) & (t <= 110)
    def read_curve(curve, offset):
        x = np.maximum(0., t - offset)
        return np.column_stack([np.interp(x, grid, curve[:, j]) for j in (0, 1)])
    def objective(delay):
        pred = read_curve(curves[0.], delay)[:, 1]
        return float(np.mean((pred[keep] - g[keep])**2))
    opt = minimize_scalar(objective, bounds=(0., 100.), method="bounded")
    delay = float(opt.x)
    scores, rows = [], []
    for fraction, curve in curves.items():
        for lag_name, lag in (("instant", 0.), ("glucose_aligned", delay)):
            pred = read_curve(curve, lag)
            atp, glu = pred[:, 0], pred[:, 1]
            name = f"local_hk_{fraction:g}_{lag_name}"
            peak_idx = int(np.argmax(curve[:, 0]))
            score = dict(scenario=name, matrix_hk_fraction=fraction, delay_s=lag,
                         peak_ratio=float(curve[peak_idx, 0]),
                         peak_time_s=float(grid[peak_idx] + lag),
                         decline_01_s=first_decline(t, atp),
                         late_530_ratio=float(atp[-1]),
                         glucose_transition_mse=float(np.mean((glu[keep]-g[keep])**2)))
            for label, mask in [("all", t >= 0), ("early", t <= 60),
                                ("rise", (t >= 60) & (t <= 300)), ("late", t >= 360)]:
                err = atp[mask] - y[mask]
                score[label + "_atp_mae"] = float(np.mean(np.abs(err)))
                score[label + "_atp_bias"] = float(np.mean(err))
            scores.append(score)
            rows.extend(dict(scenario=name, time_s=float(s), matrix_atp_ratio=float(a),
                             cyt_glucose_ratio=float(b))
                        for s, a, b in zip(t, atp, glu))
    # Compare the independent siControl group summary with each modeled
    # response. These are not the same preparation as the representative
    # Fig. 2E trace, and the graphical SEM excludes model uncertainty.
    group = next(r for r in read(DATA / "depaoli_fig2i.csv")
                 if r["condition"] == "siControl")
    peak = float(group["peak_delta_ratio"])
    minimum = float(group["minimum_delta_ratio"])
    group_rows = []
    for fraction, curve in curves.items():
        delta = curve[:, 0] - 1.
        group_rows.append(dict(
            matrix_hk_fraction=fraction, observed_control_peak_delta=peak,
            observed_control_peak_sem=float(group["peak_sem"]),
            predicted_peak_delta=float(delta.max()),
            peak_residual=float(delta.max() - peak),
            observed_control_min_delta=minimum,
            observed_control_min_sem=float(group["minimum_sem"]),
            predicted_min_delta=float(delta.min()),
            min_residual=float(delta.min() - minimum)))
    OUT.mkdir(parents=True, exist_ok=True)
    write(OUT / "revision_group_summary.csv", group_rows)
    OUT.mkdir(parents=True, exist_ok=True)
    write(OUT / "revision_scores.csv", scores)
    write(OUT / "revision_predictions.csv", rows)
    (OUT / "revision_settings.json").write_text(json.dumps({
        "status": "post-release development",
        "matrix_hk_fractions": list(curves),
        "delay_fit": "glucose trace only, squared error over separable points through 110 s",
        "fitted_delay_s": delay, "delay_bounds_s": [0, 100],
        "parameters": "Same as primary frozen model, with local HK fraction changed.",
        "solver": {"method": "BDF", "rtol": 1e-9, "atol": 1e-11, "max_step_s": 2.},
        "interpretation": "The local HK fraction is an assumed scenario, not fitted or measured."
    }, indent=2) + "\n")
    print("Glucose-only delay", round(delay, 2), "s")
    for r in sorted(scores, key=lambda r: r["all_atp_mae"]):
        print(r["scenario"], "MAE", round(r["all_atp_mae"], 4),
              "peak", round(r["peak_ratio"], 4), "at", round(r["peak_time_s"], 1), "s")


if __name__ == "__main__":
    main()
