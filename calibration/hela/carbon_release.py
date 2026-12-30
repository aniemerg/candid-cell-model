"""Score the frozen carbon forecasts against digitized Mulukutla Fig. 3B.

No fitting occurs here. All errors are prediction minus observed in
mmol/(10^9 cells hour). The primary and sensitivity files are read only.
"""
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "energy"
FROZEN = ROOT / "frozen" / "carbon"
OUT = ROOT / "outputs" / "carbon"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def key(row):
    return float(row.get("glucose_mM", row.get("nominal_glucose_mM"))), row["history"]


def main():
    observed_rows = read(DATA / "mulukutla_lactate.csv")
    observed = {key(r): float(r["lactate_mmol_per_1e9_cells_h"]) for r in observed_rows}
    if len(observed) != 10:
        raise ValueError("Expected five doses and two histories")
    forecasts = defaultdict(dict)

    def add(name, row, column="lactate_mmol_per_1e9_cells_h"):
        k = key(row)
        if k in forecasts[name]:
            raise ValueError(f"Duplicate {name}: {k}")
        forecasts[name][k] = float(row[column])

    for r in read(FROZEN / "fig3b_forecast.csv"):
        add("primary_shared_michaelis", r)
    for r in read(FROZEN / "fig3b_all_forecasts.csv"):
        add("rival_" + r["model"], r)
    for r in read(FROZEN / "fig3b_conditional_forecast.csv"):
        add("conditional_observed_glucose", r)
    for r in read(FROZEN / "fig3b_finite_volume_sensitivity.csv"):
        name = "finite_" + r["dose_axis"] + "_" + r["cells_per_mL"] + "_" + r["model"]
        add(name, r, "predicted_lactate_mmol_per_1e9_h")
    for r in read(FROZEN / "fig3b_two_state_sensitivity.csv"):
        add("two_state_n" + r["activation_exponent_fixed"], r)

    scores, residuals, contrasts, axis_sensitivity = [], [], [], []
    for name, pred in forecasts.items():
        if set(pred) != set(observed):
            raise ValueError(f"Unmatched rows in {name}")
        errors = []
        for k in sorted(observed):
            p, y = pred[k], observed[k]
            err = p - y
            errors.append(err)
            residuals.append(dict(model=name, glucose_mM=k[0], history=k[1],
                                  observed=y, predicted=p, residual=err))
        d_obs, d_pred = [], []
        for dose in sorted({k[0] for k in observed}):
            oh = observed[(dose, "HG")] - observed[(dose, "LG")]
            ph = pred[(dose, "HG")] - pred[(dose, "LG")]
            d_obs.append(oh)
            d_pred.append(ph)
            contrasts.append(dict(model=name, glucose_mM=dose, observed_hg_minus_lg=oh,
                                  predicted_hg_minus_lg=ph, residual=ph-oh))
        e = np.array(errors)
        d = np.array(d_pred) - np.array(d_obs)
        scores.append(dict(model=name, n=len(e), bias=float(e.mean()),
                           mae=float(np.abs(e).mean()), rmse=float(np.mean(e**2)**.5),
                           history_contrast_rmse=float(np.mean(d**2)**.5)))
        # A shared shift represents uncertain pixel-to-axis calibration.
        for shift in (-.015, 0., .015):
            shifted = e - shift
            axis_sensitivity.append(dict(model=name, observed_axis_shift=shift,
                                         rmse=float(np.mean(shifted**2)**.5)))
    glucose = {key(r): float(r["glucose_uptake_mmol_per_1e9_cells_h"])
               for r in read(DATA / "mulukutla_glucose.csv")}
    if set(glucose) != set(observed):
        raise ValueError("Glucose and lactate doses do not match")
    balances = []
    for k in sorted(observed):
        ratio = observed[k] / glucose[k]
        balances.append(dict(glucose_mM=k[0], history=k[1],
                             glucose_mmol_per_1e9_h=glucose[k],
                             lactate_mmol_per_1e9_h=observed[k],
                             apparent_lactate_per_glucose=ratio,
                             apparent_glucose_carbon_fraction=ratio/2))
    write(OUT / "release_scores.csv", scores)
    write(OUT / "release_residuals.csv", residuals)
    write(OUT / "release_history_contrasts.csv", contrasts)
    write(OUT / "release_axis_sensitivity.csv", axis_sensitivity)
    write(OUT / "release_carbon_balance.csv", balances)


if __name__ == "__main__":
    main()
