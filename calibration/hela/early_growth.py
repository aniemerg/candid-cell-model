"""Use early dry-mass slope to address slow transfer to a faster culture.

Development now includes all three 30-min experiments. Reserve the entire
15-min experiment after age 6. Earlier measurements are read on a common
half-hour grid. Later quarter-hour frames stay separate until release.
"""
import argparse
from collections import defaultdict
from dataclasses import asdict
import json
import math

import numpy as np
from scipy.optimize import least_squares

from runs.hela.growth import CycleLaw, EarlyGrowth, REFERENCE_PG
from runs.hela.turnover import DOUBLING_H
from .growth import SOURCE, tracks
from .measures import OUT, FROZEN, digest, read, write, write_json

AGES = np.arange(3., 6.01, .5)
GRID = np.arange(6., 72.01, .25)
MODELS = ("reference", "direct", "population", "size", "pace", "size_pace")
COHORT = ("cohort", "cohort_size")


def track_input(cell):
    lookup = {3.: cell.anchor, **dict(zip(cell.age, cell.mass))}
    return np.asarray([lookup[t] for t in AGES])


def fit(name, cells):
    if name in ("reference", "direct"):
        coeff = (math.log(2)/DOUBLING_H, 0., 0.) if name == "reference" else (.03, 0., 1.)
        return EarlyGrowth(name, coeff, (DOUBLING_H, 0., 0.))
    early = np.array([track_input(c) for c in cells])
    rates = EarlyGrowth("direct", (.03, 0., 1.), (DOUBLING_H, 0., 0.)).rates(early)[0]
    size = np.log(early[:, 0]/REFERENCE_PG)
    design = np.stack((np.ones(len(cells)), size, rates-.03), axis=1)
    cols = {"population": [0], "size": [0, 1], "pace": [0, 2], "size_pace": [0, 1, 2]}[name]
    # Estimate log growth after age 6 independently for each cell. Every
    # cell has one vote. Do not use a cell's own future slope at prediction.
    slopes = []
    for c, x in zip(cells, early):
        ok = c.age > 6.
        t = c.age[ok]-6.
        slopes.append(t @ np.log(c.mass[ok]/x[-1]) / (t @ t))
    duration = np.asarray([c.division for c in cells])

    def regress(target, scale):
        a = design[:, cols]
        p = np.linalg.lstsq(a, target, rcond=None)[0]
        result = least_squares(lambda b: (a@b-target)/scale, p, loss="soft_l1")
        co = np.zeros(3)
        co[cols] = result.x
        return tuple(map(float, co))

    return EarlyGrowth(name, regress(np.array(slopes), .004), regress(duration, 1.))


def peer_models(name, baseline, early):
    """Use only other cells' early log slopes in the same experiment.

    Compare this conditional forecast separately. It is unavailable from
    one isolated cell. The original dataset selected full-cycle tracks.
    """
    x = np.asarray(early)
    slopes = baseline.rates(x)[0]
    models = []
    for i, row in enumerate(x):
        middle = float(np.median(np.delete(slopes, i)))
        if name == "cohort_size":
            size_term = baseline.log_rate[1]
            event_term = baseline.division_age[1]
        else:
            size_term = event_term = 0.
        # Independent population timing prior. Do not make a faster
        # short-term growth rate imply a proportionally shorter cycle.
        models.append(EarlyGrowth(name, (middle, size_term, 0.),
                                   (DOUBLING_H, event_term, 0.)))
    return models


def score_cell(name, cell, age, observed, predicted, actual_div, div):
    r = predicted / observed - 1.
    at14 = age == 14
    return dict(model=name, cell=cell, frames=len(age), mape=float(np.abs(r).mean()),
                bias=float(r.mean()), mae_pg=float(np.abs(predicted-observed).mean()),
                relative_at_14h=float(r[at14][0]) if np.any(at14) else None,
                predicted_division_h=div, observed_division_h=actual_div,
                division_error_h=div-actual_div, fraction_late=float(np.mean(age > div)))


def summary(name, rows):
    values = lambda k: np.array([r[k] for r in rows if r[k] is not None])
    return dict(model=name, cells=len(rows), frames=sum(r["frames"] for r in rows),
                mean_cell_mape=float(values("mape").mean()), median_cell_mape=float(np.median(values("mape"))),
                mean_mass_bias=float(values("bias").mean()), mean_cell_mae_pg=float(values("mae_pg").mean()),
                age_14_mape=float(np.abs(values("relative_at_14h")).mean()),
                age_14_n=len(values("relative_at_14h")),
                division_mae_h=float(np.abs(values("division_error_h")).mean()),
                division_bias_h=float(values("division_error_h").mean()),
                fraction_late=float(values("fraction_late").mean()))


def develop(frozen=FROZEN, output=OUT):
    cells = tracks("development")[0] + tracks("reserved")[0]
    # Ensure that cells with gaps do not silently change the reference cohort.
    eligible = [c for c in cells if set(AGES[1:]).issubset(c.age) and np.any(c.age > 6.)]
    dest, out = frozen / "early_growth", output / "early_growth"
    by_study = []
    for hold in sorted({c.exp for c in eligible}):
        held = [c for c in eligible if c.exp == hold]
        train = [c for c in eligible if c.exp != hold]
        for name in MODELS + COHORT:
            models = (peer_models(name, fit("size", train), [track_input(c) for c in held])
                      if name in COHORT else [fit(name, train)]*len(held))
            stats = []
            for c, model in zip(held, models):
                x = track_input(c)
                ok = c.age > 6.
                stats.append(score_cell(name, c.name, c.age[ok], c.mass[ok],
                                        model.mass(x, c.age[ok]), c.division, float(model.rates(x)[2])))
            by_study.append(dict(omitted_experiment=hold, **summary(name, stats)))
    write(out / "leave_experiment_out.csv", by_study)
    cv = [dict(model=n, **{m: float(np.mean([r[m] for r in by_study if r["model"] == n]))
                           for m in ("mean_cell_mape", "division_mae_h")}) for n in MODELS+COHORT]
    chosen = min((r for r in cv if r["model"] in MODELS), key=lambda row: row["mean_cell_mape"])["model"]
    cohort_choice = min((r for r in cv if r["model"] in COHORT), key=lambda r: r["mean_cell_mape"])["model"]
    chosen_div = min((r for r in cv if r["model"] in MODELS), key=lambda row: row["division_mae_h"])["model"]
    models = {name: fit(name, eligible) for name in MODELS}
    write(out / "selection.csv", cv)
    early_input = SOURCE / "fast_early.csv.gz"
    by_cell = defaultdict(dict)
    for row in read(early_input):
        if row["dry_mass_pg"]:
            by_cell[row["cell_id"]][float(row["age_h"])] = float(row["dry_mass_pg"])
    first = json.loads((frozen / "growth/settings.json").read_text())
    original = CycleLaw(**first["models"][first["primary"]])
    predictions, inputs = [], []
    allowed = [(c, np.array([data[t] for t in AGES])) for c, data in by_cell.items()
               if set(AGES).issubset(data)]
    peers = {n: peer_models(n, models["size"], [x for _, x in allowed]) for n in COHORT}
    for i, (cell, x) in enumerate(allowed):
        inputs.append(dict(cell=cell, m3=x[0], m6=x[-1], early_slope=float(models["direct"].rates(x)[0])))
        for name, model in [*models.items(), *((n, peers[n][i]) for n in COHORT), ("previous", original)]:
            if name == "previous":
                _, div = model.events(x[0])
                # Condition the earlier forecast on the identical age-6 mass.
                path = model.mass(x[0], GRID)
                path = x[-1] * path/path[0]
            else:
                _, _, div = model.rates(x)
                path = model.mass(x, GRID)
            for t, m in zip(GRID, path):
                predictions.append(dict(cell=cell, model=name, age_h=t, mass_pg=m, division_h=div))
    write(dest / "forecast.csv.gz", predictions)
    write(dest / "starting_inputs.csv", inputs)
    write_json(dest / "settings.json", dict(
        phase="15 min live HeLa, Liu Dataset S1 sheet 4. No G1/S fluorescence",
        inputs="7 half-hourly samples at ages 3 through 6. Ignore quarter-hour inputs.",
        score="Mean cell-wise absolute relative mass error at all observed ages > 6, and division age MAE",
        mass_choice=chosen, division_choice=chosen_div, cohort_choice=cohort_choice,
        cohort_assumption="Median early growth of other eligible cells, no future ages, same experiment",
        training=len(eligible),
        development_exclusions=len(cells)-len(eligible), new_with_inputs=len(inputs),
        new_total=143, seen_any_early=len(by_cell), previous=asdict(original),
        models={name: asdict(m) for name, m in models.items()},
        input_sha256=digest(early_input), forecast_sha256=digest(dest / "forecast.csv.gz")))
    print(len(inputs), "cells", chosen, chosen_div, asdict(models[chosen]))


def release(frozen=FROZEN, output=OUT):
    dest, out = frozen / "early_growth", output / "early_growth"
    settings = json.loads((dest / "settings.json").read_text())
    if digest(dest / "forecast.csv.gz") != settings["forecast_sha256"]:
        raise ValueError("Forecast has changed")
    lookup, div = defaultdict(dict), {}
    for row in read(dest / "forecast.csv.gz"):
        key = row["model"], row["cell"]
        lookup[key][float(row["age_h"])] = float(row["mass_pg"])
        div[key] = float(row["division_h"])
    obs, actual_division = defaultdict(dict), {}
    for r in read(SOURCE / "fast_late.csv.gz"):
        c, t = r["cell_id"], float(r["age_h"])
        if r["dry_mass_pg"]:
            obs[c][t] = float(r["dry_mass_pg"])
        if r["event"] == "Division":
            actual_division[c] = t
    per_cell, scores = [], []
    for name in (*settings["models"], *COHORT, "previous"):
        detail = []
        for c in sorted(obs):
            key = name, c
            if key not in lookup or c not in actual_division:
                continue
            age = np.array(sorted(t for t in obs[c] if t <= actual_division[c]))
            p = np.array([lookup[key][t] for t in age])
            y = np.array([obs[c][t] for t in age])
            detail.append(score_cell(name, c, age, y, p, actual_division[c], div[key]))
        scores.append(summary(name, detail))
        per_cell.extend(detail)
        print(name, len(detail), f'{scores[-1]["mean_cell_mape"]:.3%}',
              f'division {scores[-1]["division_mae_h"]:.2f} h')
    write(out / "transfer.csv", scores)
    write(out / "transfer_cells.csv.gz", per_cell)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("phase", choices=("development", "release"))
    args = cli.parse_args()
    (develop if args.phase == "development" else release)()
