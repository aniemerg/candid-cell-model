"""Does the low-glucose response improve across unspecified well geometries?

Singh et al., doi:10.1038/s41388-019-0975-3 Fig 4A, 72 h vehicle bars.
The central response already informed development. Repeat without fitting
inoculum, volume, carbon sources or bar readings. Use one 25 mM denominator
for both ratios in an experiment, including every perturbed reading.
"""

from dataclasses import replace
from itertools import product
from math import log2
from pathlib import Path
from statistics import mean
import sys

from runs.hela.cell import Cell
from runs.hela.shared import configure
from ..singh import configuration, LEVELS
from ..singh_release import observed
from ..measures import OUT, write, write_json

DEST = OUT / "feeding_sensitivity"
CASES = ("stain", "large", "sparse", "dense", "high_gln", "pyruvate")
MODELS = ("study", "net", "shared")


def trial(case, model, g):
    cfg, u = configuration(case, g)
    if model != "study":
        cfg = configure(cfg)
        if model == "net":
            cfg = replace(cfg, glucose_support=None)
    cell = Cell(cfg)
    tr = cell.integrate((0, 8, 16), u)
    rows = tr.rows()
    for start in (16, 32, 48, 64):
        tr = tr.continue_with([start + 8, start + 16] if start < 64 else [72], renew_carbon=True)
        rows += tr.rows()
    return [
        dict(
            case=case,
            model=model,
            initial_glucose_mM=g,
            cells0=cfg.well.initial_cells,
            mL=cfg.well.medium_ml,
            initial_gln_mM=u.glutamine_mM,
            initial_pyruvate_mM=u.pyruvate_mM,
            time_h=v["time_h"],
            fold=v["cells"] / cfg.well.initial_cells,
            cells=v["cells"],
            glucose_mM=v["glucose_mM"],
            gln_mM=v["glutamine_mM"],
            PI_fraction=v["PI_fraction"],
            min_physical=v["min_physical"],
            carbon_error_pmol=v["carbon_error_pmol"],
            protein_error_pg=v["protein_error_pg"],
            energy_error_fmol=v["energy_error_fmol"],
            population_error=v["population_error"],
        )
        for v in rows
    ]


def values(pred, key):
    return [pred[g] / pred[25] for g in (1, 5)] if key == "ratio" else [pred[g] for g in LEVELS]


def loss(p, t):
    return mean(abs(log2(x / y)) for x, y in zip(p, t, strict=True))


def envelope(a, b, key, obs):
    # For fixed denominator, each difference of absolute log errors is
    # monotone in its numerator. Thus extremal numerators are endpoints.
    # In log denominator the sum is piecewise linear, with kinks exactly
    # at numerator / either prediction. Evaluate every interior kink too.
    def limits(g):
        x, w = obs[g]
        return x - w, x + w

    deltas = []
    if key == "fold":
        for y in product(*(limits(g) for g in LEVELS)):
            deltas.append(loss(b, y) - loss(a, y))
    else:
        lo, hi = limits(25)
        for y in product(limits(1), limits(5)):
            d = {lo, hi}
            for model in (a, b):
                for x, p in zip(y, model, strict=True):
                    if lo < x / p < hi:
                        d.add(x / p)
            for z in d:
                r = [x / z for x in y]
                deltas.append(loss(b, r) - loss(a, r))
    return min(deltas), max(deltas)


def experiment(dest=DEST):
    obs = observed()
    point = {g: obs[g][0] for g in LEVELS}
    profiles, scores = [], []
    for case in CASES:
        p = {}
        for model in MODELS:
            p[model] = {}
            for glc in LEVELS:
                rows = trial(case, model, glc)
                profiles += rows
                p[model][glc] = rows[-1]["fold"]
        for key in ("ratio", "fold"):
            target = values(point, key)
            y = values(p["shared"], key)
            for ref in ("study", "net"):
                x = values(p[ref], key)
                lo, hi = envelope(x, y, key, obs)
                now, old = loss(y, target), loss(x, target)
                scores.append(
                    dict(
                        case=case,
                        metric=key,
                        reference=ref,
                        reference_mae=old,
                        shared_mae=now,
                        change=now - old,
                        read_change_min=lo,
                        read_change_max=hi,
                        shared_1=y[0],
                        shared_5=y[1],
                        shared_25=y[2] if key == "fold" else None,
                    )
                )
                if ref == "study":
                    print(case, key, *(round(k, 5) for k in (old, now, lo, hi)), flush=True)
        write(dest / "profiles.csv", profiles)
        write(dest / "scores.csv", scores)
    write_json(
        dest / "basis.json",
        dict(
            source="https://doi.org/10.1038/s41388-019-0975-3 Fig 4A, 72 h HeLa vehicle count folds, 16 h feeding. All outcomes previously known. No fitting.",
            model="Study is the original PI-linked study-specific cell. Net retains every shared parameter except the partial glucose limit on biosynthetic demand. Shared is the unchanged common cell.",
            wells="Stain is the central 50000-cell inoculum with 10/6 mL medium. Alternatives change one assumption to 10 mL, 10000 or 200000 cells, glutamine 4 mM, or pyruvate 1 mM. "
            "They do not establish the true medium or plate type. The 1, 5 and 25 mM glucose arms share all assumptions.",
            metric="MAE of log2 errors for absolute count folds, or 1 and 5 mM divided by 25 mM. The change subtracts each reference from the shared error on the same bar readings. "
            "A negative interval means improvement throughout ±0.2 fold graphical uncertainty. The denominator is varied jointly, including interior breakpoints. These envelopes do not measure biological variance.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
