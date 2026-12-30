"""Post-release development of the fixed-exponent two-state carbon law.

Fit only Fig. 3A glucose. Fig. 3B is read solely for postselection scoring.
The original forecast files are never written. Excluding a dose from
scoring removes its held-fold error, without changing other fold fits.
"""
import numpy as np
from scipy.optimize import least_squares

from .carbon import DATA, OUT, fit, predict, read_glucose, unpack, write_csv
from .carbon_release import read, key

MODELS = ("michaelis", "history_michaelis", "history_hill", "two_state_n4")
FRACTION = 10.1 / (2 * 5.4)  # independent Del Dotto transfer, retained from forecast


def state_response(x, glucose, history):
    v, k, basal, kh, kl = x
    mid = np.where(history == "HG", kh, kl)
    ratio = (glucose / mid)**4
    return v * glucose / (k + glucose) * (basal + (1-basal)*ratio/(1+ratio))


def state_fit(g, h, y):
    best = None
    for kh, kl in ((.3, 8.), (1., 10.), (2., 20.), (5., 2.)):
        result = least_squares(lambda x: state_response(x, g, h)-y,
                               [350., .5, .3, kh, kl],
                               bounds=([1., .001, 0., .001, .001],
                                       [5000., 500., 1., 500., 500.]),
                               x_scale="jac", max_nfev=1500)
        if best is None or result.cost < best.cost:
            best = result
    return best


def train(model, g, h, y):
    if model == "two_state_n4":
        return state_fit(g, h, y).x
    return fit(model, g, h, y).x


def estimate(model, x, g, h):
    if model == "two_state_n4":
        return state_response(x, g, h)
    return predict(model, x, g, h)


def parameter_record(axis, model, x):
    if model == "two_state_n4":
        v, k, b, kh, kl = x
        return dict(dose_axis=axis, model=model, vmax=v, basal_half=k,
                    basal_fraction=b, activation_hg=kh, activation_lg=kl, hill=4.)
    v, kh, kl, n = unpack(model, x)
    return dict(dose_axis=axis, model=model, vmax=v, basal_half="",
                basal_fraction="", activation_hg=kh, activation_lg=kl, hill=n)


def metrics(rows):
    glucose = np.array([r["glucose_residual_nmol"] for r in rows])
    lactate = np.array([r["lactate_residual_mmol"] for r in rows])
    lookup = {(r["nominal_glucose_mM"], r["history"]): r for r in rows}
    contrasts = []
    for dose in sorted({r["nominal_glucose_mM"] for r in rows}, key=float):
        hg, lg = lookup[(dose, "HG")], lookup[(dose, "LG")]
        contrasts.append(hg["lactate_residual_mmol"] - lg["lactate_residual_mmol"])
    return dict(n=len(rows), glucose_rmse_nmol=float(np.mean(glucose**2)**.5),
                lactate_rmse_mmol=float(np.mean(lactate**2)**.5),
                lactate_bias_mmol=float(lactate.mean()),
                contrast_rmse_mmol=float(np.mean(np.array(contrasts)**2)**.5))


def main():
    rows = read_glucose()
    lactate = {key(r): float(r["lactate_mmol_per_1e9_cells_h"])
               for r in read(DATA / "mulukutla_lactate.csv")}
    h = np.array([r["history"] for r in rows])
    y = np.array([float(r["glucose_uptake_nmol_per_1e6_cells_h"]) for r in rows])
    dose = np.array([float(r["nominal_glucose_mM"]) for r in rows])
    observed_l = np.array([lactate[(float(d), s)] for d, s in zip(dose, h)])
    cv_rows, full_rows, fold_scores, influence, params = [], [], [], [], []

    for axis in ("nominal_glucose_mM", "plot_glucose_mM_estimate"):
        g = np.array([float(r[axis]) for r in rows])
        for model in MODELS:
            full = train(model, g, h, y)
            params.append(parameter_record(axis, model, full))
            fitted = estimate(model, full, g, h)
            cv = np.empty_like(y)
            for d in np.unique(dose):
                held = dose == d
                x = train(model, g[~held], h[~held], y[~held])
                cv[held] = estimate(model, x, g[held], h[held])
            these = []
            for i, row in enumerate(rows):
                for phase, q, dest in (("full_development", fitted[i], full_rows),
                                       ("held_dose", cv[i], cv_rows)):
                    l = 2 * FRACTION * q / 1000
                    record = dict(dose_axis=axis, model=model,
                                  nominal_glucose_mM=row["nominal_glucose_mM"],
                                  history=h[i], phase=phase,
                                  glucose_observed_nmol=y[i], glucose_predicted_nmol=q,
                                  glucose_residual_nmol=q-y[i],
                                  lactate_observed_mmol=observed_l[i],
                                  lactate_predicted_mmol=l,
                                  lactate_residual_mmol=l-observed_l[i])
                    dest.append(record)
                    if phase == "held_dose":
                        these.append(record)
            for d in np.unique(dose):
                subset = [r for r in these if float(r["nominal_glucose_mM"]) == d]
                by_history = {r["history"]: r for r in subset}
                hg, lg = by_history["HG"], by_history["LG"]
                observed_contrast = hg["lactate_observed_mmol"] - lg["lactate_observed_mmol"]
                predicted_contrast = hg["lactate_predicted_mmol"] - lg["lactate_predicted_mmol"]
                fold_scores.append(dict(dose_axis=axis, model=model, held_glucose_mM=d,
                                        observed_hg_minus_lg=observed_contrast,
                                        predicted_hg_minus_lg=predicted_contrast,
                                        contrast_residual=predicted_contrast-observed_contrast,
                                        **metrics(subset)))
            for excluded in ("none", *[str(d) for d in np.unique(dose)]):
                kept = [r for r in these if excluded == "none"
                        or float(r["nominal_glucose_mM"]) != float(excluded)]
                influence.append(dict(dose_axis=axis, model=model,
                                      excluded_scoring_dose=excluded, **metrics(kept)))

    write_csv(OUT / "revision_parameters.csv", params)
    write_csv(OUT / "revision_development_rows.csv", full_rows)
    write_csv(OUT / "revision_cv_rows.csv", cv_rows)
    write_csv(OUT / "revision_cv_folds.csv", fold_scores)
    write_csv(OUT / "revision_cv_influence.csv", influence)


if __name__ == "__main__":
    main()
