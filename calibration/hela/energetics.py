"""Predict the reserved glucose-switch series without reading its outcomes.

Run from the HeLa worktree with PYTHONPATH=src:. python -B -m
calibration.hela.energetics --freeze. Existing frozen files cannot be replaced.
The solver is used for this focused calibration, never for a whole-cell run.
"""
import argparse
import csv
from dataclasses import asdict, replace
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from runs.hela.energetics import (
    EnergyParameters, EnergyState, energy_derivative, energy_fluxes,
    make_energy_model, sensor_readouts,
)

ROOT = Path(__file__).resolve().parent
FROZEN = ROOT / "frozen/energetics"
OUTPUTS = ROOT / "outputs/energetics"
TIMES = (0., 1., 2., 5., 10., 20., 30., 60., 120., 180., 300., 480., 600.)
SENSOR = dict(atp_kd_mM=.66, atp_range=2.3, glucose_range=1.5)
# These bracket plausible uncalibrated in-cell sensor responses. They are not CIs.
SENSOR_BOUNDS = dict(atp_kd_mM=(.3, .66, 1.2), atp_range=(1.5, 2.3, 3.0),
                     glucose_range=(1.25, 1.5, 1.75))


def scenarios():
    base = EnergyParameters()
    return {
        "primary": base,
        "short_reserve": replace(base, glycolytic_tau_s=1., reserve_seconds=60.,
                                 glucose_efflux_tau_s=5., atp_per_oxygen=4.0),
        "long_reserve": replace(base, glycolytic_tau_s=30., reserve_seconds=1800.,
                                glucose_efflux_tau_s=60., atp_per_oxygen=5.3),
    }


def rates(y, model, glucose):
    p, c = model.parameters, model.carbon
    return energy_fluxes(EnergyState.from_vector(y), model, glucose,
                         c.glut1_reference, c.ldha_reference)


def solve(model, times, glucose, rate_scale=1.):
    def rhs(t, y):
        state = EnergyState.from_vector(y)
        return tuple(rate_scale * x for x in energy_derivative(state, rates(y, model, glucose)))
    result = solve_ivp(rhs, (0., float(times[-1])), model.initial.vector(),
                       t_eval=times, method="BDF", rtol=1e-9, atol=1e-11,
                       max_step=2.)
    if not result.success:
        raise RuntimeError(result.message)
    return result.y.T


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sensor_range(state, model):
    values = [
        sensor_readouts(state, model, kd, ar, gr)
        for kd in SENSOR_BOUNDS["atp_kd_mM"]
        for ar in SENSOR_BOUNDS["atp_range"]
        for gr in SENSOR_BOUNDS["glucose_range"]
    ]
    a = np.array(values)
    return a.min(axis=0), a.max(axis=0)


def sensitivity_scenarios():
    """One-factor changes around the original frozen prediction."""
    base = EnergyParameters()
    vc = base.cell_pl * (1 - base.matrix_volume_fraction)
    vm = base.cell_pl * base.matrix_volume_fraction
    # Arai local concentrations, interpreted as two effective volumes.
    # Scale the unmeasured ADP and AMP by Zhao's whole-cell ratios.
    scale = (4.6 * vc + 1.9 * vm) / base.atp_fmol
    return {
        "arai_pool_scale": (replace(base, atp_fmol=base.atp_fmol*scale,
                                    adp_fmol=base.adp_fmol*scale,
                                    amp_fmol=base.amp_fmol*scale), 1.),
        "short_glycolytic_delay": (replace(base, glycolytic_tau_s=1.), 1.),
        "long_glycolytic_delay": (replace(base, glycolytic_tau_s=30.), 1.),
        "short_fuel_reserve": (replace(base, reserve_seconds=60.), 1.),
        "long_fuel_reserve": (replace(base, reserve_seconds=1800.), 1.),
        "low_oxygen_yield": (replace(base, atp_per_oxygen=4.), 1.),
        "high_oxygen_yield": (replace(base, atp_per_oxygen=5.3), 1.),
        "room_temperature_q10_2": (base, 2 ** ((23. - 37.) / 10.)),
    }


def freeze_sensitivity():
    """Append a separately named forecast without changing the first freeze."""
    if not (FROZEN / "predictions.csv").exists():
        raise SystemExit("Freeze the primary predictions first.")
    paths = [FROZEN / n for n in ("sensitivity_predictions.csv",
                                  "sensitivity_extremes.csv", "sensitivity_settings.json")]
    if any(p.exists() for p in paths):
        raise SystemExit("Sensitivity predictions already exist. Preserve them.")
    rows, extremes = [], []
    dense_times = np.linspace(0., 600., 2401)
    for name, (parameters, scale) in sensitivity_scenarios().items():
        model = make_energy_model(parameters)
        vectors = solve(model, np.array(TIMES), 0., scale)
        for t, v in zip(TIMES, vectors):
            state = EnergyState.from_vector(v)
            atp, glu = sensor_readouts(state, model, **SENSOR)
            rows.append({"scenario": name, "time_s": t, "matrix_atp_ratio": atp,
                         "cyt_glucose_ratio": glu, **asdict(state)})
        dense = solve(model, dense_times, 0., scale)
        a = np.array([sensor_readouts(EnergyState.from_vector(y), model, **SENSOR)
                      for y in dense])
        extremes.append({"scenario": name, "peak_matrix_ratio": float(a[:, 0].max()),
                         "peak_time_s": float(dense_times[a[:, 0].argmax()]),
                         "matrix_ratio_600s": float(a[-1, 0]),
                         "cyt_glucose_ratio_600s": float(a[-1, 1])})
    write_csv(paths[0], rows)
    write_csv(paths[1], extremes)
    settings = {
        "scenarios": {n: {"parameters": asdict(p), "rate_scale": scale}
                      for n, (p, scale) in sensitivity_scenarios().items()},
        "sensor": SENSOR, "times_s": TIMES,
        "interpretation": "One-factor sensitivity, no reserved outcomes used.",
        "temperature": "Q10=2 is an assumed uniform rate multiplier, not a measured HeLa Q10.",
        "arai": "Local ATP 4.6/1.9 mM times assumed effective volumes. ADP and AMP scale by Zhao ratios.",
        "solver": {"method": "BDF", "rtol": 1e-9, "atol_fmol": 1e-11, "max_step_s": 2.},
    }
    paths[2].write_text(json.dumps(settings, indent=2) + "\n")
    print(json.dumps(extremes, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--freeze", action="store_true")
    parser.add_argument("--freeze-sensitivity", action="store_true")
    args = parser.parse_args()
    if args.freeze_sensitivity:
        if args.freeze:
            raise SystemExit("Choose one freeze operation")
        freeze_sensitivity()
        return
    if args.freeze and FROZEN.exists() and any(FROZEN.iterdir()):
        raise SystemExit("Frozen predictions already exist. Preserve them.")
    OUTPUTS.mkdir(parents=True, exist_ok=True)
    if args.freeze:
        FROZEN.mkdir(parents=True, exist_ok=True)

    settings = {
        "scope": "Depaoli Fig. 2C–F, no outcomes used",
        "input": {"glucose_before_mM": 10., "glucose_after_mM": 0.,
                  "switch_s": 0., "temperature": "room temperature",
                  "oxygen_mM": .2, "history": "HG",
                  "glut1_and_ldha": "shared carbon reference active amounts"},
        "scenarios": {name: asdict(p) for name, p in scenarios().items()},
        "sensor": SENSOR, "sensor_sensitivity": SENSOR_BOUNDS,
        "times_s": TIMES, "solver": {"method": "BDF", "rtol": 1e-9,
                                      "atol_fmol": 1e-11, "max_step_s": 2.},
        "interpretation": "Conditional scenario envelope, not a statistical confidence interval.",
    }
    predictions, bounds, reference, extremes = [], [], [], []
    by_time = {}
    dense_times = np.linspace(0., 600., 2401)
    for name, p in scenarios().items():
        model = make_energy_model(p)
        # Basal fluxes and closure are useful for comparing independent sources.
        initial_rates = rates(model.initial.vector(), model, p.glucose_reference_mM)
        reference.append({"scenario": name, **asdict(model.initial),
                          **asdict(initial_rates),
                          "other_cyt_demand_ref": model.other_cyt_demand_ref,
                          "matrix_demand_ref": model.matrix_demand_ref,
                          "ant_vmax": model.ant_vmax, "ak_vmax": model.ak_vmax})
        states = solve(model, np.array(TIMES), 0.)
        for t, vector in zip(TIMES, states):
            state = EnergyState.from_vector(vector)
            atp, glucose = sensor_readouts(state, model, **SENSOR)
            low, high = sensor_range(state, model)
            flux = rates(vector, model, 0.)
            row = {"scenario": name, "time_s": t, **asdict(state),
                   "matrix_atp_ratio": atp, "cyt_glucose_ratio": glucose,
                   "oxygen_fmol_s": flux.oxygen, "lactate_fmol_s": flux.lactate,
                   "translation_residues_s": flux.residues_s,
                   "matrix_atp_mM": state.matrix_atp / (p.cell_pl*p.matrix_volume_fraction),
                   "cyt_atp_mM": state.cyt_atp / (p.cell_pl*(1-p.matrix_volume_fraction))}
            predictions.append(row)
            by_time.setdefault(t, []).append((low, high))
        dense = solve(model, dense_times, 0.)
        readouts = np.array([sensor_readouts(EnergyState.from_vector(y), model, **SENSOR)
                             for y in dense])
        extremes.append({"scenario": name,
                         "peak_matrix_ratio": float(readouts[:, 0].max()),
                         "peak_time_s": float(dense_times[readouts[:, 0].argmax()]),
                         "matrix_ratio_600s": float(readouts[-1, 0]),
                         "cyt_glucose_ratio_600s": float(readouts[-1, 1])})
    for t, vals in by_time.items():
        lows = np.array([v[0] for v in vals]).min(axis=0)
        highs = np.array([v[1] for v in vals]).max(axis=0)
        bounds.append({"time_s": t, "matrix_atp_ratio_low": lows[0],
                       "matrix_atp_ratio_high": highs[0],
                       "cyt_glucose_ratio_low": lows[1], "cyt_glucose_ratio_high": highs[1]})
    dest = FROZEN if args.freeze else OUTPUTS
    write_csv(dest / "predictions.csv", predictions)
    write_csv(dest / "bounds.csv", bounds)
    write_csv(dest / "reference.csv", reference)
    write_csv(dest / "extremes.csv", extremes)
    (dest / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")
    print(json.dumps(extremes, indent=2))


if __name__ == "__main__":
    main()
