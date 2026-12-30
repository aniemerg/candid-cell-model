"""Fit effective HeLa glucose uptake, and freeze unseen lactate forecasts.

Run with PYTHONPATH=src:. python -B -m calibration.hela.carbon.
Only Fig. 3A and independent basal Del Dotto values are read. No Fig. 3B
data or lactic-acidosis data are read by this module.
"""
import csv
import hashlib
import json
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from runs.hela.carbon import CarbonParameters, carbon_flux

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "energy"
OUT = ROOT / "outputs" / "carbon"
FROZEN = ROOT / "frozen" / "carbon"
MODELS = ("michaelis", "hill", "history_michaelis", "history_hill")


def read_glucose():
    with (DATA / "mulukutla_glucose.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def unpack(model, x):
    if model == "michaelis":
        v, k = x
        return v, k, k, 1.0
    if model == "hill":
        v, k, n = x
        return v, k, k, n
    if model == "history_michaelis":
        v, kh, kl = x
        return v, kh, kl, 1.0
    if model == "history_hill":
        return tuple(x)
    raise ValueError(model)


def predict(model, x, glucose, history):
    v, kh, kl, n = unpack(model, x)
    k = np.where(history == "HG", kh, kl)
    ratio = np.power(glucose / k, n)
    return v * ratio / (1 + ratio)


def fit(model, glucose, history, measured):
    has_history = model.startswith("history")
    has_hill = model.endswith("hill")
    # Broad numerical bounds, not measured kinetic constants. Multiple starts
    # reduce local-minimum dependence. A bound hit signals weak identification.
    lower = [1.0] + [0.001] * (2 if has_history else 1) + ([0.4] if has_hill else [])
    upper = [5000.0] + [500.0] * (2 if has_history else 1) + ([12.0] if has_hill else [])
    best = None
    for k0 in (0.3, 1.5, 5.0, 20.0):
        for n0 in ((1.0, 3.0, 7.0) if has_hill else (1.0,)):
            x0 = [350.0, k0] + ([k0 * 3] if has_history else []) + ([n0] if has_hill else [])
            result = least_squares(
                lambda x: predict(model, x, glucose, history) - measured,
                x0, bounds=(lower, upper), max_nfev=3000,
                x_scale="jac", ftol=1e-10, xtol=1e-10, gtol=1e-10,
            )
            if best is None or result.cost < best.cost:
                best = result
    return best


def evaluate(rows, dose_column):
    g = np.array([float(r[dose_column]) for r in rows])
    h = np.array([r["history"] for r in rows])
    y = np.array([float(r["glucose_uptake_nmol_per_1e6_cells_h"]) for r in rows])
    summaries, residuals, fits = [], [], {}
    for model in MODELS:
        full = fit(model, g, h, y)
        fits[model] = full.x
        cv = np.empty_like(y)
        for dose in sorted(set(r["nominal_glucose_mM"] for r in rows), key=float):
            held = np.array([r["nominal_glucose_mM"] == dose for r in rows])
            fold = fit(model, g[~held], h[~held], y[~held])
            cv[held] = predict(model, fold.x, g[held], h[held])
        fitted = predict(model, full.x, g, h)
        v, kh, kl, n = unpack(model, full.x)
        summaries.append(dict(dose_axis=dose_column, model=model, parameters=len(full.x),
                              vmax=v, k_hg=kh, k_lg=kl, hill=n,
                              fit_rmse=float(np.mean((fitted-y)**2)**.5),
                              cv_rmse=float(np.mean((cv-y)**2)**.5),
                              cv_mae=float(np.mean(np.abs(cv-y))),
                              jac_condition=float(np.linalg.cond(full.jac)),
                              bound_hit=bool(np.any(full.active_mask))))
        for i, row in enumerate(rows):
            residuals.append(dict(dose_axis=dose_column, model=model,
                                  nominal_glucose_mM=row["nominal_glucose_mM"],
                                  history=row["history"], observed=y[i],
                                  fitted=fitted[i], residual=fitted[i]-y[i],
                                  held_prediction=cv[i], held_residual=cv[i]-y[i]))
    return summaries, residuals, fits


def main():
    rows = read_glucose()
    primary, residuals, fits = evaluate(rows, "nominal_glucose_mM")
    sensitivity, sensitivity_residuals, _ = evaluate(rows, "plot_glucose_mM_estimate")
    write_csv(OUT / "comparison.csv", primary + sensitivity)
    write_csv(OUT / "residuals.csv", residuals + sensitivity_residuals)
    by_fold = []
    for axis in ("nominal_glucose_mM", "plot_glucose_mM_estimate"):
        for model in MODELS:
            for dose in sorted(set(r["nominal_glucose_mM"] for r in rows), key=float):
                r = [v for v in residuals + sensitivity_residuals
                     if v["dose_axis"] == axis and v["model"] == model
                     and v["nominal_glucose_mM"] == dose]
                err = np.array([v["held_residual"] for v in r])
                by_fold.append(dict(dose_axis=axis, model=model, held_glucose_mM=dose,
                                    held_rmse=float(np.mean(err**2)**.5),
                                    held_sse=float(np.sum(err**2))))
    write_csv(OUT / "held_dose_errors.csv", by_fold)
    influence = []
    for axis in ("nominal_glucose_mM", "plot_glucose_mM_estimate"):
        for model in MODELS:
            selected = [r for r in by_fold if r["dose_axis"] == axis and r["model"] == model]
            for excluded in ("none", "25"):
                kept = [r for r in selected if r["held_glucose_mM"] != excluded]
                influence.append(dict(dose_axis=axis, model=model, excluded_scoring_dose=excluded,
                                      rmse=float((sum(r["held_sse"] for r in kept) / (2*len(kept)))**.5)))
    write_csv(OUT / "cv_influence.csv", influence)
    chosen = min(primary, key=lambda r: r["cv_rmse"])
    model = chosen["model"]
    v, kh, kl, n = unpack(model, fits[model])
    # One independent 24 h basal experiment supplies a carbon fraction only.
    # It is not a paired measurement of this study's fluxes.
    fraction = 10.1 / (2 * 5.4)
    p = CarbonParameters(vmax=float(v), k_hg=float(kh), k_lg=float(kl), hill=float(n),
                         lactate_fraction=fraction, lactate_capacity=2*float(v)*1.25)
    forecast = []
    for row in rows:
        g = float(row["nominal_glucose_mM"])
        h = row["history"]
        flux = carbon_flux(g, h, p.glut1_reference, p.ldha_reference, p)
        forecast.append(dict(glucose_mM=g, history=h,
                             glucose_nmol_per_1e6_cells_h=flux.glucose_uptake,
                             lactate_nmol_per_1e6_cells_h=flux.lactate_release,
                             lactate_mmol_per_1e9_cells_h=flux.lactate_release/1000,
                             unassigned_glucose_nmol_per_1e6_cells_h=flux.unassigned_glucose,
                             lactate_linked_atp_nmol_per_1e6_cells_h=flux.lactate_linked_atp))
    digest = hashlib.sha256((DATA / "mulukutla_glucose.csv").read_bytes()).hexdigest()
    write_csv(FROZEN / "fig3b_forecast.csv", forecast)
    all_forecasts = []
    all_parameters = {}
    for alternative in ("michaelis", "history_michaelis", "history_hill"):
        av, ah, al, an = unpack(alternative, fits[alternative])
        ap = CarbonParameters(vmax=float(av), k_hg=float(ah), k_lg=float(al),
                              hill=float(an), lactate_fraction=fraction,
                              lactate_capacity=2*float(av)*1.25)
        all_parameters[alternative] = asdict(ap)
        for row in rows:
            g = float(row["nominal_glucose_mM"])
            h = row["history"]
            flux = carbon_flux(g, h, ap.glut1_reference, ap.ldha_reference, ap)
            all_forecasts.append(dict(model=alternative, glucose_mM=g, history=h,
                                      glucose_nmol_per_1e6_cells_h=flux.glucose_uptake,
                                      lactate_nmol_per_1e6_cells_h=flux.lactate_release,
                                      lactate_mmol_per_1e9_cells_h=flux.lactate_release/1000))
    write_csv(FROZEN / "fig3b_all_forecasts.csv", all_forecasts)
    # Conditional on measured Fig. 3A uptake, independent of uptake-model error.
    conditional = []
    for row in rows:
        uptake = float(row["glucose_uptake_nmol_per_1e6_cells_h"])
        lactate = 2 * fraction * uptake
        conditional.append(dict(glucose_mM=float(row["nominal_glucose_mM"]),
                                history=row["history"],
                                glucose_nmol_per_1e6_cells_h=uptake,
                                lactate_nmol_per_1e6_cells_h=lactate,
                                lactate_mmol_per_1e9_cells_h=lactate/1000))
    write_csv(FROZEN / "fig3b_conditional_forecast.csv", conditional)
    write_json(FROZEN / "alternative_parameters.json", all_parameters)
    write_json(FROZEN / "parameters.json", dict(model=model, parameters=asdict(p),
               glucose_data_sha256=digest, selection="minimum grouped leave-dose-out RMSE",
               target="Mulukutla 2014 Fig 3B, unseen lactate efflux",
               assumptions="Del Dotto basal lactate/glucose ratio transferred; no net uptake",
               units="flux nmol / million cells / hour"))
    write_json(OUT / "selection.json", dict(selected=model, parameters=asdict(p),
               note="No Fig 3B measurements were read. See carbon README for assumptions."))


def finite_volume():
    """Separate closed-volume sensitivity with the paper's sampling schedule.

    The reported rate is a regression slope, so fit the slope of the simulated
    extracellular concentrations rather than the instantaneous initial rate.
    """
    from scipy.integrate import solve_ivp

    rows = read_glucose()
    h = np.array([r["history"] for r in rows])
    y = np.array([float(r["glucose_uptake_nmol_per_1e6_cells_h"]) for r in rows])
    t = np.array([0., 2., 4., 6.])
    centered = t - t.mean()
    weights = centered / (centered @ centered)
    bounds_rows, fits_rows, predictions = [], [], []
    fraction = 10.1 / (2 * 5.4)
    # 2e6 cells/mL × 1 nmol/1e6 cells/h = 0.002 mM/h.
    # Different densities are hypothetical sensitivity cases.
    for axis, density in (("nominal_glucose_mM", 2e6),
                          ("plot_glucose_mM_estimate", 2e6),
                          ("nominal_glucose_mM", 1e6),
                          ("nominal_glucose_mM", 4e6)):
        g0 = np.array([float(r[axis]) for r in rows])
        scale = density / 1e6 / 1000
        for i, row in enumerate(rows):
            # With all sample concentrations in [0,G0], OLS slope cannot
            # be more negative than -0.2 G0 mM/h for these four times.
            bound = 0.2 * g0[i] / scale
            bounds_rows.append(dict(dose_axis=axis, cells_per_mL=density,
                                    nominal_glucose_mM=row["nominal_glucose_mM"],
                                    history=row["history"], initial_glucose_mM=g0[i],
                                    observed_nmol_per_1e6_h=y[i],
                                    maximum_ols_nmol_per_1e6_h=bound,
                                    exceeds_bound=bool(y[i] > bound)))
        for model in ("michaelis", "history_michaelis", "history_hill"):
            has_history = model.startswith("history")
            has_hill = model.endswith("hill")
            lower = [1.] + [.001] * (2 if has_history else 1) + ([.4] if has_hill else [])
            upper = [5000.] + [500.] * (2 if has_history else 1) + ([12.] if has_hill else [])

            def slope_rate(x):
                def rhs(_, g):
                    return -scale * predict(model, x, np.maximum(g, 0), h)
                sol = solve_ivp(rhs, (0., 6.), g0, t_eval=t, rtol=2e-7, atol=1e-9)
                if not sol.success:
                    raise RuntimeError(sol.message)
                return -(sol.y @ weights) / scale

            best = None
            for k0 in (.3, 2., 8.):
                x0 = [500., k0] + ([k0 * 3] if has_history else []) + ([2.] if has_hill else [])
                trial = least_squares(lambda x: slope_rate(x) - y, x0,
                                      bounds=(lower, upper), x_scale="jac",
                                      max_nfev=500, ftol=2e-6, xtol=2e-6, gtol=2e-6)
                if best is None or trial.cost < best.cost:
                    best = trial
            v, kh, kl, n = unpack(model, best.x)
            fitted = slope_rate(best.x)
            fits_rows.append(dict(dose_axis=axis, cells_per_mL=density, model=model,
                                  vmax=v, k_hg=kh, k_lg=kl, hill=n,
                                  rmse=float(np.mean((fitted-y)**2)**.5),
                                  bound_hit=bool(np.any(best.active_mask))))
            for i, row in enumerate(rows):
                predictions.append(dict(dose_axis=axis, cells_per_mL=density, model=model,
                                        nominal_glucose_mM=row["nominal_glucose_mM"],
                                        history=row["history"], observed_nmol_per_1e6_h=y[i],
                                        fitted_ols_nmol_per_1e6_h=fitted[i],
                                        predicted_lactate_mmol_per_1e9_h=2*fraction*fitted[i]/1000))
    write_csv(OUT / "finite_volume_bounds.csv", bounds_rows)
    write_csv(OUT / "finite_volume_fits.csv", fits_rows)
    write_csv(FROZEN / "fig3b_finite_volume_sensitivity.csv", predictions)


def two_state():
    """Explore a bounded low/high activity mixture with fixed steepness.

    A preconditioned state changes the apparent activation midpoint. This
    phenomenological mixture has no inferred switching rates or hysteresis
    dynamics. Fixed exponents 2 and 4 expose sensitivity to steepness.
    """
    rows = read_glucose()
    g = np.array([float(r["nominal_glucose_mM"]) for r in rows])
    h = np.array([r["history"] for r in rows])
    y = np.array([float(r["glucose_uptake_nmol_per_1e6_cells_h"]) for r in rows])

    def response(x, glucose, history, n):
        v, k, basal_fraction, kh, kl = x
        mid = np.where(history == "HG", kh, kl)
        activation = (glucose / mid)**n
        activation = activation / (1 + activation)
        return v * glucose / (k + glucose) * (basal_fraction + (1-basal_fraction)*activation)

    def fit_state(g0, h0, y0, n):
        best = None
        for kh, kl in ((.3, 8.), (1., 10.), (2., 20.), (5., 2.)):
            result = least_squares(lambda x: response(x, g0, h0, n)-y0,
                                   [350., .5, .3, kh, kl],
                                   bounds=([1., .001, 0., .001, .001],
                                           [5000., 500., 1., 500., 500.]),
                                   x_scale="jac", max_nfev=1500)
            if best is None or result.cost < best.cost:
                best = result
        return best

    summaries, residuals, predictions = [], [], []
    fraction = 10.1 / (2 * 5.4)
    for n in (2., 4.):
        full = fit_state(g, h, y, n)
        cv = np.empty_like(y)
        for dose in np.unique(g):
            held = g == dose
            fold = fit_state(g[~held], h[~held], y[~held], n)
            cv[held] = response(fold.x, g[held], h[held], n)
        fitted = response(full.x, g, h, n)
        v, k, basal, kh, kl = full.x
        summaries.append(dict(activation_exponent_fixed=n, vmax=v, basal_half_mM=k,
                              basal_fraction=basal, activation_hg_mM=kh, activation_lg_mM=kl,
                              fit_rmse=float(np.mean((fitted-y)**2)**.5),
                              cv_rmse=float(np.mean((cv-y)**2)**.5),
                              bound_hit=bool(np.any(full.active_mask))))
        for i, row in enumerate(rows):
            residuals.append(dict(activation_exponent_fixed=n, glucose_mM=g[i], history=h[i],
                                  observed=y[i], fitted=fitted[i], residual=fitted[i]-y[i],
                                  held_prediction=cv[i], held_residual=cv[i]-y[i]))
            predictions.append(dict(activation_exponent_fixed=n, glucose_mM=g[i], history=h[i],
                                    glucose_nmol_per_1e6_cells_h=fitted[i],
                                    lactate_mmol_per_1e9_cells_h=2*fraction*fitted[i]/1000))
    write_csv(OUT / "two_state_comparison.csv", summaries)
    write_csv(OUT / "two_state_residuals.csv", residuals)
    write_csv(FROZEN / "fig3b_two_state_sensitivity.csv", predictions)


if __name__ == "__main__":
    if sys.argv[1:] == ["--finite-volume"]:
        finite_volume()
    elif sys.argv[1:] == ["--two-state"]:
        two_state()
    elif sys.argv[1:]:
        raise SystemExit("Use no arguments, --finite-volume or --two-state")
    else:
        main()
