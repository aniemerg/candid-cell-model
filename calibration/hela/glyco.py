"""Resolve the Asp and Tyr intermediate, conserving the original modified total.

Fit only the APB Q intermediates here. S2 total-modification fits never use
the S3 intermediates beyond the initial admissibility projection. The S3
glycosylated points are derived differences and receive no weight. Cross-dose
omissions here are conditional on earlier fits to S2 totals at BOTH doses.
"""
from argparse import ArgumentParser
from dataclasses import asdict
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from runs.hela.context import Context
from runs.hela.queuine import (
    DONORS_UM, K_ACCEPTOR, K_DONOR, Pulse, solve_glyco, solve_pulse,
)
from .measures import OUT, native, write, write_json
from .qdata import assays, DOSES, TIMES

GENES = ("QTMAN", "QTGAL")
NAMES = ("Asp", "Tyr")
MODELS = {
    "pulse": ("equal", "array_fixed"),
    "pulse_revision": ("protected_pair",),
    "accessibility": ("two_rates", "acid_signal", "array_two_rates", "array_ratio_two_rates",
                      "sequence_ratio_two_rates"),
}
ASSUMED = np.array((1., .1))  # l05_qtman, l06_qtgal, 1/T, expressed at 1 µM/U here


def available_models(root=OUT):
    models = {}
    for folder, names in MODELS.items():
        data = json.loads((root / folder / "fits.json").read_text())["models"]
        for name in names:
            models[name] = Pulse(**data[name]["model"])
    return models


def donor_factor(donor=DONORS_UM):
    return np.asarray(donor) / (np.asarray(donor) + K_DONOR)


def enzyme_amounts(context=Context()):
    return np.array([context.amount(g) for g in GENES])


def predictions(model, total, inputs, capacity, indices, law="saturating",
                *, rtol=5e-7, method="LSODA", scale=1.):
    """Solve amounts, and divide by the entire tRNA pool including protected G34."""
    values = []
    for i in indices:
        gly = solve_glyco(model, total[i], inputs.initial[i, 4:], capacity, TIMES,
                          rtol=rtol, method=method, law=law, acceptor_k=np.asarray(K_ACCEPTOR)*scale)
        q = total[i].y[3:5] - gly.y
        fractions = q / np.array(model.pools[2:])[:, None]
        if np.min(fractions) < -2e-5 or np.min(gly.y) < -2e-5:
            raise ArithmeticError("Intermediate or product below zero")
        values.append(fractions)
    return np.array(values)


def estimate(model, total, inputs, indices, law="saturating", scale=1.):
    target = inputs.measured[list(indices), 4:, 1:]

    def difference(log_v):
        predicted = predictions(model, total, inputs, np.exp(log_v), indices, law, scale=scale)
        return (predicted[:, :, 1:] - target).ravel()

    # The first-order law has units h^-1. Saturating capacity is U/h, an
    # apparent combination of abundance, turnover and donor saturation.
    x0 = np.array((.7, 1.5)) if law == "linear" else np.array(model.pools[2:]) * [.4, .6]
    result = least_squares(difference, np.log(x0), diff_step=3e-4,
                           bounds=(np.log(1e-6), np.log(50.)), ftol=1e-7, xtol=1e-7)
    if not result.success:
        raise RuntimeError(result.message)
    return np.exp(result.x)


def calibrate(output=OUT, names=None):
    inputs = assays()
    enzyme = enzyme_amounts()
    observed = inputs.measured[:, 4:]
    fits, summary, detail, points, implied = {}, [], [], [], []
    models = available_models(output)
    for name, model in models.items():
        if names and name not in names:
            continue
        total = [solve_pulse(model, dose, inputs.initial[i, :4], TIMES, dense=True, rtol=1e-9)
                 for i, dose in enumerate(DOSES)]
        fits[name] = {}
        for law in ("none", "illustrative", "copies_only", "linear", "saturating"):
            calibration = {"none": np.zeros(2), "illustrative": ASSUMED*donor_factor(),
                           "copies_only": enzyme*donor_factor()}.get(law)
            form = "linear" if law == "linear" else "saturating"
            if calibration is None:
                calibration = estimate(model, total, inputs, (0, 1), form)
            fitted = predictions(model, total, inputs, calibration, (0, 1), form)
            cross = np.empty_like(fitted)
            for i, dose in enumerate(DOSES):
                other = (1-i,)
                capacity = (estimate(model, total, inputs, other, form)
                            if law in ("linear", "saturating") else calibration)
                cross[i] = predictions(model, total, inputs, capacity, (i,), form)[0]
                for j, species in enumerate(NAMES):
                    y = observed[i, j]
                    p = cross[i, j]
                    detail.append(dict(exchange=name, law=law, omitted_dose_nM=dose, species=species,
                                       parameter=capacity[j], unit="h^-1" if law=="linear" else "uM/h",
                                       peak_error_h=TIMES[np.argmax(p)]-TIMES[np.argmax(y)],
                                       **native(p[1:], y[1:])))
                    for k, t in enumerate(TIMES):
                        points.append(dict(exchange=name, law=law, dose_nM=dose, species=species,
                                           time_h=t, observed_Q=y[k], fitted_Q=fitted[i, j, k],
                                           omitted_Q=p[k], total_modified=total[i].y[3+j,k]/model.pools[2+j],
                                           fitted_glyco=total[i].y[3+j,k]/model.pools[2+j]-fitted[i,j,k]))
            summary.append(dict(exchange=name, law=law, calibration_mae=native(
                fitted[:, :, 1:], observed[:, :, 1:])["mae"], **native(cross[:, :, 1:], observed[:, :, 1:])))
            fits[name][law] = dict(capacity=calibration.tolist(),
                                   unit="h^-1" if law == "linear" else "uM/h")
            if law == "saturating":
                solution = predictions(model, total, inputs, calibration, (0, 1), form,
                                       rtol=1e-9, method="Radau")
                fits[name][law]["solver_delta_fraction"] = float(np.max(abs(solution-fitted)))
                for j, gene in enumerate(GENES):
                    imputed_kcat = calibration[j]/(enzyme[j]*donor_factor()[j])
                    implied.append(dict(exchange=name, gene=gene, measured_studies=1 if j==0 else 3,
                                        assumed_active_uM=enzyme[j], acceptor_Km_uM=K_ACCEPTOR[j],
                                        donor_uM=DONORS_UM[j], donor_Km_uM=K_DONOR[j],
                                        capacity_uM_h=calibration[j], implied_turnover_h_inv=imputed_kcat,
                                        implied_turnover_s_inv=imputed_kcat/3600,
                                        donor_saturating_floor_h_inv=calibration[j]/enzyme[j]))
        print(name, "omitted-dose MAE", " ".join(f'{r["law"]}={r["mae"]:.4f}'
                                                  for r in summary[-5:]), flush=True)
    out = output / "glyco"
    write(out / "transfer.csv", summary)
    write(out / "transfer_curves.csv", detail)
    write(out / "fractions.csv.gz", points)
    write(out / "turnover_scenarios.csv", implied)
    write_json(out / "fits.json", dict(
        donors_uM=DONORS_UM, assumed_active_uM=tuple(enzyme),
        note="Capacities absorb stock, donor and catalysis. Only the saturating case is a finite enzyme law.",
        models=fits))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--models", nargs="+")
    cli.add_argument("--out", type=Path, default=OUT)
    args = cli.parse_args()
    calibrate(args.out, args.models)
