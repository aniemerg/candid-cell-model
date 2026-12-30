"""Reference fits and complete-curve leave-outs for four HeLa tRNAs.

The first 4 × 2 curves are all development data. Omitted curves measure
sensitivity to the cross-species and cross-dose restrictions. The measured
start is known in every fold. No post-zero sample of the held curve is used.
"""
from argparse import ArgumentParser
from dataclasses import asdict, dataclass
from functools import lru_cache
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from runs.hela.context import Context
from runs.hela.queuine import KCAT_H, SPECIES, Pulse, solve_pulse
from .qdata import DOSES, TIMES, assays, pool_scenarios
from .measures import OUT, DATA, digest, native, trajectory, write, write_json


@dataclass(frozen=True)
class Choice:
    name: str
    pool: str = "equal"
    capacity: str = "fit"  # fixed, fit, or census (fit pool scale at fixed kcat)
    law: str = "product"
    ramp: bool = False
    empirical: str = ""
    protection: str = ""
    reversible: bool = False
    observation_only: bool = False


BASE = (
    Choice("pooled", empirical="pool"),
    Choice("separate", empirical="split"),
    Choice("onset", empirical="delay"),
    Choice("equal_fixed", capacity="fixed"),
    Choice("array_fixed", "array", "fixed"),
    Choice("sequence_fixed", "sequence", "fixed"),
    Choice("equal"),
    Choice("array", "array"),
    Choice("sequence", "sequence"),
    Choice("array_census", "array", "census"),
    Choice("sequence_census", "sequence", "census"),
    Choice("array_ratio", "array_ratio"),
    Choice("sequence_ratio", "sequence_ratio"),
    Choice("pingpong", law="pingpong"),
)


@lru_cache(maxsize=1)
def inputs():
    return assays(), pool_scenarios(), Context()


def empirical(choice, coefficients, initial, times=TIMES):
    """One base rate or four, common dose ratio, optional onset in each dose."""
    n = 1 if choice.empirical == "pool" else 4
    rate = coefficients[:n]
    doses = np.array([1., coefficients[n]])
    onset = coefficients[-2:] if choice.empirical == "delay" else np.zeros(2)
    t = np.maximum(np.asarray(times)[None, :] - onset[:, None], 0.)
    exposure = t * doses[:, None]
    return 1 - (1 - initial[:, :4, None]) * np.exp(-rate[None, :, None] * exposure[:, None, :])


def split_parameters(choice, coefficients, *, pool_scale=1., fixed_kcat=KCAT_H,
                     context=None, trna_loss=0.):
    """Scale rates by measured protein estimates. Do not infer a new RNA pool per dose."""
    _, pools, base = inputs()
    c = context or base
    uptake, wh, wa, wd = coefficients[:4]
    kcat = fixed_kcat
    if choice.capacity == "fit":
        kcat = coefficients[4]
    if choice.capacity == "census":
        pool_scale *= coefficients[4]
    accessible = [1., 1., 1., 1.]
    mixing = coefficients[-1] if choice.reversible else 0.
    if choice.reversible:
        coefficients = coefficients[:-1]
    if choice.protection == "tyr":
        accessible[3] = 1. - coefficients[-1]
    elif choice.protection == "both":
        accessible[2:] = [1.-coefficients[-1]] * 2
    elif choice.protection == "independent":
        accessible[2:] = [1.-coefficients[-2], 1.-coefficients[-1]]
    recovery = (1., 1.)
    if choice.observation_only:
        recovery = tuple(map(float, accessible[2:]))
        accessible = [1.]*4
    transit = coefficients[4 + (choice.capacity != "fixed")] if choice.ramp else 0.
    return Pulse(tuple(float(x) for x in pools[choice.pool] * pool_scale),
                 float(uptake), float(kcat), tuple(map(float, (wh, wa, wd, 1.))),
                 c.tgt()[2], c.growth, trna_loss=trna_loss, law=choice.law,
                 ramp_h=float(transit), accessible=tuple(map(float, accessible)),
                 mixing_h=float(mixing), acid_recovery=recovery)


def curves(model, *, rtol=2.e-7, method="LSODA", times=TIMES, initial=None):
    """Return total modification and the joint base pool at both doses."""
    if initial is None:
        initial = inputs()[0].initial[:, :4]
    amounts = np.array([solve_pulse(model, dose, f0, times, rtol=rtol, method=method).y
                        for dose, f0 in zip(DOSES, initial)])
    observed = amounts[:, 1:5] * (model.observation_gain / np.array(model.pools))[None, :, None]
    return observed, amounts[:, 0]


def setup(choice):
    """Numerical bounds are exploration limits. They are not measurement errors."""
    if choice.empirical:
        n = 1 if choice.empirical == "pool" else 4
        names = (["rate_h_inv"] if n == 1 else [f"k_{g}_h_inv" for g in SPECIES]) + ["low_high"]
        x = ([1.] if n == 1 else [2., .6, 2.5, .5]) + [.4]
        lo, hi = [.005]*n + [.01], [40.]*n + [3.]
        if choice.empirical == "delay":
            names += ["onset_high_h", "onset_low_h"]
            # Allow an onset arbitrarily close to zero on the fitting log scale.
            x += [.32, .8]
            lo += [1e-6, 1e-6]
            hi += [3., 4.]
    else:
        p = inputs()[1][choice.pool].sum()
        names = ["uptake_u_h", "weight_His", "weight_Asn", "weight_Asp"]
        x = [p*2.5, 3., 1., 6.]
        lo = [.005, .01, .01, .01]
        hi = [500., 300., 300., 300.]
        if choice.capacity == "fit":
            names += ["kcat_h"]
            x += [p * 9.]
            lo += [.03 * KCAT_H]
            hi += [10 * KCAT_H]
        if choice.capacity == "census":
            # Scale the proposed total tRNA count. A moving inaccessible
            # fraction would need a separate observation equation.
            names += ["rna_count_multiplier"]
            x += [min(1., 2./p)]
            lo += [.01]
            hi += [3.]
        if choice.ramp:
            names += ["transit_h"]
            x += [.4]
            lo += [.005]
            hi += [8.]
        if choice.protection:
            if choice.protection == "independent":
                names += ["protected_Asp"]
                x += [.05]
                lo += [1e-5]
                hi += [.4]
            names += ["protected_acid" if choice.protection == "both" else "protected_Tyr"]
            x += [.12]
            lo += [1e-5]
            hi += [.4]
        if choice.observation_only:
            names = [k.replace("protected", "unrecovered") for k in names]
        if choice.reversible:
            names += ["mixing_h_inv"]
            x += [.08]
            lo += [.0001]
            hi += [20.]
    return names, *map(np.array, (x, lo, hi))


def fit(choice, mask=None, *, multistart=True, warm=None, rtol=2e-7, extra=None):
    """Unit-weighted squared residuals of post-initial fractions, excluding masked entries."""
    obs = inputs()[0]
    target = obs.measured[:, :4]
    use = np.ones_like(target, dtype=bool) if mask is None else mask.copy()
    use[:, :, 0] = False
    names, x0, lo, hi = setup(choice)
    extra = extra or {}

    def predict(x):
        if choice.empirical:
            return empirical(choice, x, obs.initial)
        return curves(split_parameters(choice, x, **extra), rtol=rtol)[0]

    def residual(theta):
        return (predict(np.exp(theta)) - target)[use]

    starts = [x0] if warm is None else [np.asarray(warm)]
    if multistart and not choice.empirical:
        alternate = x0.copy()
        alternate[:4] *= [2., 1.2, .2, 3.]
        starts.append(alternate)
    if multistart and choice.empirical == "delay":
        starts.append(np.r_[x0[:-2], .55, 1.25])
    fits = []
    for start in starts:
        # A finite difference larger than the integration noise is needed
        # when LSODA changes its internal steps near depletion.
        fit = least_squares(residual, np.log(np.clip(start, lo, hi)),
                            bounds=(np.log(lo), np.log(hi)), diff_step=2e-4,
                            x_scale="jac", ftol=5e-8, xtol=1e-7, gtol=1e-7,
                            max_nfev=140)
        fits.append(fit)
    winner = min(fits, key=lambda s: s.cost)
    coefficients = np.exp(winner.x)
    values = dict(zip(names, map(float, coefficients)))
    on_limit = [k for k, v, a, b in zip(names, coefficients, lo, hi)
                if min(v/a, b/v) < 1.001]
    predicted = predict(coefficients)
    model = None if choice.empirical else split_parameters(choice, coefficients, **extra)
    return dict(name=choice.name, variables=values, bounds=dict(zip(names, zip(lo.tolist(), hi.tolist()))),
                limit=on_limit, converged=bool(winner.success), nfev=winner.nfev,
                rmse_by_start=[math.sqrt(2*s.cost/np.sum(use)) for s in fits],
                fit=native(predicted[use], target[use]),
                model=asdict(model) if model else None), predicted


def boundary_results(choice, prediction, observations):
    for i, dose in enumerate(DOSES):
        for j, species in enumerate(SPECIES):
            yield dict(model=choice.name, dose_nM=dose, species=species,
                       **trajectory(TIMES, observations[i, j], prediction[i, j]))


def train(choices=BASE, destination=OUT / "pulse", *, multistart=True):
    target = inputs()[0].measured[:, :4]
    details, rankings, per_curve, points = {}, [], [], []
    for choice in choices:
        result, prediction = fit(choice, multistart=multistart)
        details[choice.name] = result
        model = result["model"]
        detail = list(boundary_results(choice, prediction, target))
        per_curve.extend(detail)
        if model:
            y, free = curves(Pulse(**model), rtol=5e-10, method="Radau")
            max_numerical = float(np.max(np.abs(y - prediction)))
        else:
            max_numerical = None
        rankings.append(dict(model=choice.name, variables=len(result["variables"]),
                             **result["fit"], max_solver_change=max_numerical,
                             mean_abs_t50_h=np.mean([abs(d["t50_error_h"]) for d in detail
                                                     if d["t50_error_h"] is not None]),
                             bracket_hits=sum(d["within_bracket"] or 0 for d in detail),
                             paired_t50=sum(d["t50_error_h"] is not None for d in detail),
                             fitted_kcat_ratio=model["kcat_h"]/KCAT_H if model else None,
                             pool_uM=sum(model["pools"]) if model else None,
                             limit=" ".join(result["limit"]), converged=result["converged"]))
        for i, dose in enumerate(DOSES):
            for j, species in enumerate(SPECIES):
                for k, time in enumerate(TIMES):
                    value = prediction[i, j, k]
                    points.append(dict(model=choice.name, dose_nM=dose, species=species,
                                       time_h=time, observed=target[i, j, k],
                                       predicted=value, residual=value-target[i, j, k],
                                       free_q_uM=free[i, k] if model else None))
        print(choice.name, f'MAE {result["fit"]["mae"]:.5f} RMSE {result["fit"]["rmse"]:.5f}',
              result["nfev"], result["limit"], flush=True)
    write_json(destination / "fits.json", dict(sha256=digest(DATA / "zhang/measurements.csv"),
                                               measured_start=True, models=details))
    write(destination / "fits.csv", rankings)
    write(destination / "per_curve.csv", per_curve)
    write(destination / "residuals.csv", points)
    return details


def cross_validate(choices, destination=OUT / "pulse", *, multistart=True):
    """Complete trajectories are omitted before optimization. No full-fit warm starts."""
    target = inputs()[0].measured[:, :4]
    records, scores, points = [], [], []
    for choice in choices:
        model_predictions = np.empty_like(target)
        for i, dose in enumerate(DOSES):
            for j, species in enumerate(SPECIES):
                keep = np.ones_like(target, dtype=bool)
                keep[i, j] = False
                result, prediction = fit(choice, keep, multistart=multistart)
                model_predictions[i, j] = prediction[i, j]
                record = dict(model=choice.name, dose_nM=dose, species=species,
                              training_n=result["fit"]["n"], converged=result["converged"],
                              limits=" ".join(result["limit"]),
                              **trajectory(TIMES, target[i, j], prediction[i, j]))
                records.append(record)
                for k, t in enumerate(TIMES):
                    points.append(dict(model=choice.name, dose_nM=dose, species=species, time_h=t,
                                       observed=target[i, j, k], prediction=prediction[i, j, k],
                                       residual=prediction[i, j, k]-target[i, j, k],
                                       parameters=" ".join(f"{k}={v:.9g}" for k, v in result["variables"].items())))
        block = records[-8:]
        value = dict(model=choice.name, **native(model_predictions[:, :, 1:], target[:, :, 1:]),
                     mean_abs_t50_h=np.mean([abs(d["t50_error_h"]) for d in block
                                             if d["t50_error_h"] is not None]),
                     bracket_hits=sum(d["within_bracket"] or 0 for d in block),
                     paired_t50=sum(d["t50_error_h"] is not None for d in block),
                     worst_curve_mae=max(d["mae"] for d in block),
                     converged=sum(d["converged"] for d in block))
        scores.append(value)
        print(choice.name, f'left-out MAE {value["mae"]:.5f} RMSE {value["rmse"]:.5f}',
              f'{value["bracket_hits"]}/8 timing brackets', flush=True)
        write(destination / "omitted_summary.csv", scores)
        write(destination / "omitted_curves.csv", records)
        write(destination / "omitted_predictions.csv", points)
    return scores


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fit", "omit", "both"), default="both", nargs="?")
    parser.add_argument("--dest", type=Path, default=OUT / "pulse")
    parser.add_argument("--models", type=str, nargs="+")
    args = parser.parse_args()
    selected = [c for c in BASE if not args.models or c.name in args.models]
    if args.mode in ("fit", "both"):
        train(selected, args.dest)
    if args.mode in ("omit", "both"):
        cross_validate(selected, args.dest)
