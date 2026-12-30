"""Forecast dry mass and event ages from one early HeLa measurement per cell.

The development command reads only two complete experiments and a 3 h
input from each new cell. The release command evaluates the locked grid
without refitting. All ages are measured from the source Birth event.
"""
from argparse import ArgumentParser
from collections import defaultdict
from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from runs.hela.growth import ANCHOR_H, REFERENCE_PG, CycleLaw, euler_lotka
from runs.hela.turnover import DOUBLING_H
from .measures import DATA, OUT, FROZEN, ROOT, digest, native, read, write, write_json

SOURCE = DATA / "growth"
AGES = np.arange(ANCHOR_H, 72.5, .5)
MODELS = ("no_gain", "reference", "size_clock", "timer", "linear", "exponential", "allometric",
          "phase_exponential", "phase_allometric")


@dataclass(frozen=True)
class Cell:
    exp: str
    name: str
    anchor: float
    age: np.ndarray
    mass: np.ndarray
    g1: float
    division: float


def tracks(partition):
    points = defaultdict(dict)
    for r in read(SOURCE / f"{partition}_mass_trajectories.csv.gz"):
        if r["dry_mass_pg"] and r["since_birth_h"]:
            key = (r["experiment"], r["cell_id"])
            t = float(r["since_birth_h"])
            if t in points[key]:
                raise ValueError(f"Duplicate time {key}, {t}")
            points[key][t] = float(r["dry_mass_pg"])
    cells, exclusions = [], []
    for r in read(SOURCE / f"{partition}_mass_cells.csv.gz"):
        key = r["experiment"], r["cell_id"]
        values = points[key]
        age = np.array(sorted(t for t in values if t > ANCHOR_H))
        incomplete = any(not r[k] for k in ("birth_movie_h", "g1s_movie_h", "interdivision_h"))
        reason = ("no_3h_input" if ANCHOR_H not in values else "missing_events" if incomplete
                  else "no_later_mass" if not len(age) else "")
        if reason:
            exclusions.append(dict(experiment=key[0], cell=key[1], reason=reason))
            continue
        mass = np.array([values[t] for t in age])
        g1 = float(r["g1s_movie_h"]) - float(r["birth_movie_h"])
        cells.append(Cell(*key, values[ANCHOR_H], age, mass, g1, float(r["interdivision_h"])))
    return cells, exclusions


def event_fit(cells, use_size):
    """Robust regressions of G1 duration and later duration vs log early size."""
    x = np.log(np.array([c.anchor for c in cells]) / REFERENCE_PG)
    t = np.array([[c.g1, c.division-c.g1] for c in cells])
    central = np.median(t, axis=0)
    if not use_size:
        return tuple(map(float, (*central, 0., 0.)))

    def residual(p):
        return (p[:2] + x[:, None]*p[2:] - t).ravel()

    # One-hour transition to the linear tail, twice the frame spacing.
    result = least_squares(residual, [*central, 0., 0.], loss="soft_l1", f_scale=1.)
    return tuple(map(float, result.x))


def fit(name, cells):
    if name in ("reference", "no_gain"):
        k = math.log(2.)/DOUBLING_H if name == "reference" else 0.
        # Historical average interdivision scale. 40% G1 is a coarse timer.
        return CycleLaw(name, 1., k, k, .4*DOUBLING_H, .6*DOUBLING_H)
    if name == "size_clock":
        # Transfer size slopes, but keep the population timing prior at
        # 450 pg. Experiments 1 and 2 have similar early masses yet their
        # median interdivision times differ by 5.5 h.
        _, _, slope1, slope2 = event_fit(cells, True)
        k = math.log(2.)/DOUBLING_H
        return CycleLaw(name, 1., k, k, .4*DOUBLING_H, .6*DOUBLING_H, slope1, slope2)
    events = event_fit(cells, name != "timer")
    phase = name.startswith("phase_")
    power_fit = name.endswith("allometric")
    n_rates = 2 if phase else 1
    fixed_power = 0. if name == "linear" else 1.
    m0 = np.concatenate([np.full_like(c.mass, c.anchor) for c in cells])
    age = np.concatenate([c.age for c in cells])
    obs = np.concatenate([c.mass for c in cells])
    weights = np.concatenate([np.full_like(c.mass, 1/math.sqrt(len(c.mass))) for c in cells])

    def build(p):
        return CycleLaw(name, float(p[-1]) if power_fit else fixed_power,
                        float(p[0]), float(p[n_rates-1]), *events)

    def objective(p):
        # Equal contribution per cell, on log mass, not per observed frame.
        return weights * np.log(build(p).mass(m0, age)/obs)

    x0 = [.03]*n_rates + ([.7] if power_fit else [])
    upper = [.15]*n_rates + ([1.] if power_fit else [])
    res = least_squares(objective, x0, bounds=(0., upper), xtol=1e-11, ftol=1e-11)
    if not res.success:
        raise RuntimeError(res.message)
    return build(res.x)


def forecast(law, m, grid):
    g1, div = law.events(m)
    return float(g1), float(div), law.mass(m, grid)


def cell_error(cell, prediction):
    g1, div, mass = prediction
    err = mass - cell.mass
    relative = err/cell.mass
    at14 = np.flatnonzero(cell.age == 14.)
    return dict(cell=cell.name, experiment=cell.exp, start_pg=cell.anchor, n=len(err),
                actual_g1_h=cell.g1, predicted_g1_h=g1, g1_error_h=g1-cell.g1,
                actual_division_h=cell.division, predicted_division_h=div,
                division_error_h=div-cell.division, mass_mae_pg=float(np.abs(err).mean()),
                mass_mape=float(np.abs(relative).mean()), mass_relative_bias=float(relative.mean()),
                rms_log_mass=float(np.sqrt(np.mean(np.log(mass/cell.mass)**2))),
                fraction_observed_after_predicted_division=float(np.mean(cell.age > div)),
                relative_error_at_14h=relative[at14[0]] if len(at14) else None,
                last_age_h=cell.age[-1], last_mass_pg=cell.mass[-1], projected_last_pg=mass[-1])


def summarize(rows):
    col = lambda field: np.array([row[field] for row in rows if row[field] is not None])
    return dict(cells=len(rows), later_frames=sum(row["n"] for row in rows),
                cell_mean_mape=float(col("mass_mape").mean()),
                cell_median_mape=float(np.median(col("mass_mape"))),
                cell_mean_mae_pg=float(col("mass_mae_pg").mean()),
                mean_log_rmse=float(col("rms_log_mass").mean()),
                mass_bias_fraction=float(col("mass_relative_bias").mean()),
                g1_mae_h=float(np.abs(col("g1_error_h")).mean()),
                division_mae_h=float(np.abs(col("division_error_h")).mean()),
                g1_bias_h=float(col("g1_error_h").mean()),
                division_bias_h=float(col("division_error_h").mean()),
                division_within_2h=float(np.mean(np.abs(col("division_error_h")) <= 2)),
                age_14_mape=float(np.abs(col("relative_error_at_14h")).mean()),
                age_14_n=len(col("relative_error_at_14h")),
                fraction_late=float(col("fraction_observed_after_predicted_division").mean()))


def context_stats(cells):
    durations = np.array([c.division for c in cells])
    rates = np.array([np.polyfit(c.age, np.log(c.mass), 1)[0] for c in cells])
    population = euler_lotka(durations)
    return dict(cells=len(cells), median_m3_pg=float(np.median([c.anchor for c in cells])),
                median_g1_h=float(np.median([c.g1 for c in cells])),
                median_division_h=float(np.median(durations)), mean_division_h=float(durations.mean()),
                median_log_mass_slope_h_inv=float(np.median(rates)),
                euler_lotka_h_inv=population, inferred_population_doubling_h=math.log(2)/population)


def develop(frozen=FROZEN, output=OUT):
    out, dest = output / "growth", frozen / "growth"
    cells, omitted = tracks("development")
    studies = sorted({c.exp for c in cells})
    cv, full, context = [], {}, {}
    for study in studies:
        train = [c for c in cells if c.exp != study]
        evaluation = [c for c in cells if c.exp == study]
        context[study] = context_stats(evaluation)
        for name in MODELS:
            model = fit(name, train)
            errors = [cell_error(c, forecast(model, c.anchor, c.age)) for c in evaluation]
            cv.append(dict(omitted_experiment=study, model=name, **summarize(errors)))
    for name in MODELS:
        full[name] = fit(name, cells)
    # Primary mass law by out-of-experiment mass error. For identical mass
    # predictions (timer and exponential), use event error to break ties.
    def criterion(name):
        rows = [r for r in cv if r["model"] == name]
        return (round(float(np.mean([r["cell_mean_mape"] for r in rows])), 7),
                float(np.mean([r["g1_mae_h"] + r["division_mae_h"] for r in rows])))
    selected = min(MODELS, key=criterion)
    event_choice = min(("reference", "timer", "size_clock", "exponential"),
                       key=lambda n: criterion(n)[1])
    scores = [dict(model=n, mean_exp_mape=criterion(n)[0], sum_event_mae_h=criterion(n)[1])
              for n in MODELS]
    write(out / "leave_experiment_out.csv", cv)
    write(out / "selection.csv", scores)
    initial = read(SOURCE / "anchors.csv")
    predictions = []
    for r in initial:
        if not r["mass_pg"]:
            continue
        anchor = float(r["mass_pg"])
        for name, model in full.items():
            g1, div, masses = forecast(model, anchor, AGES)
            for t, m in zip(AGES, masses):
                predictions.append(dict(experiment=r["experiment"], cell=r["cell_id"], model=name,
                                        m3_pg=anchor, age_h=t, dry_mass_pg=m,
                                        predicted_g1_h=g1, predicted_division_h=div))
    write(dest / "forecast.csv.gz", predictions)
    info = dict(development=context, exclusions=omitted, inputs="Mass at age 3 h only",
                primary=selected, event_candidate=event_choice,
                event_criterion="lower equal-study sum of G1/S and division MAE, scored separately",
                criterion="lowest equal-study cell-mean relative mass error, event MAE breaks ties",
                boundaries="Undivided potential dry mass through 72 h; score at observed ages only. Report division timing separately.",
                decision="Each cell contributes its mean error after the start. Include age 14 h separately.",
                models={k: asdict(v) for k, v in full.items()},
                forecast_sha256=digest(dest / "forecast.csv.gz"),
                inputs_sha256={p: digest(SOURCE / p) for p in
                              ("anchors.csv", "development_mass_cells.csv.gz",
                               "development_mass_trajectories.csv.gz")},
                runtime_sha256=digest(ROOT / "runs/hela/growth.py"))
    write_json(dest / "settings.json", info)
    print(selected, context, asdict(full[selected]), flush=True)


def release(frozen=FROZEN, output=OUT):
    out, dest = output / "growth", frozen / "growth"
    settings = json.loads((dest / "settings.json").read_text())
    if settings["forecast_sha256"] != digest(dest / "forecast.csv.gz"):
        raise ValueError("Changed growth forecast")
    table = defaultdict(dict)
    event = {}
    for row in read(dest / "forecast.csv.gz"):
        key = row["experiment"], row["cell"], row["model"]
        table[key][float(row["age_h"])] = float(row["dry_mass_pg"])
        event[key] = float(row["predicted_g1_h"]), float(row["predicted_division_h"])
    cells, excluded = tracks("reserved")
    scores, per_cell, residuals = [], [], []
    series = defaultdict(list)
    for name in settings["models"]:
        rows = []
        for c in cells:
            key = (c.exp, c.name, name)
            if abs(c.anchor - table[key][ANCHOR_H]) > 1e-5:
                raise ValueError(f"Unexpected initial mass for {key}")
            p = np.array([table[key][t] for t in c.age])
            row = cell_error(c, (*event[key], p))
            rows.append(row)
            per_cell.append(dict(model=name, **row))
            for t, y, v in zip(c.age, c.mass, p):
                series[name, t].append((v, y))
        scores.append(dict(model=name, **summarize(rows)))
    for (name, t), values in sorted(series.items()):
        p, y = np.array(values).T
        residuals.append(dict(model=name, age_h=t, **native(p, y),
                              mean_observed_pg=y.mean(), mean_predicted_pg=p.mean(),
                              mape=np.abs(p/y - 1).mean()))
    write(out / "transfer.csv", scores)
    write(out / "transfer_cells.csv.gz", per_cell)
    write(out / "transfer_by_age.csv", residuals)
    write_json(out / "transfer_context.json",
               dict(excluded=excluded, primary=settings["primary"], **context_stats(cells)))
    for row in scores:
        print(row["model"], f'{row["cell_mean_mape"]:.3%}',
              f'G1/S {row["g1_mae_h"]:.2f} h, division {row["division_mae_h"]:.2f} h')


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("phase", choices=("development", "release"))
    cli.add_argument("--frozen", type=Path, default=FROZEN)
    cli.add_argument("--out", type=Path, default=OUT)
    args = cli.parse_args()
    (develop if args.phase == "development" else release)(args.frozen, args.out)
