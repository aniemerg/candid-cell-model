"""Score direct counts and within-assay ratios, with common digitization perturbations."""

from itertools import product
import json
from math import log2
from pathlib import Path
import sys

from .singh import LOCK, LEVELS
from .measures import read, write, write_json, native, DATA, OUT, digest

DEST = OUT / "singh"
PATH = DATA / "live_transfer" / "singh_2020_fig4a_vehicle.csv"


def observed():
    return {
        int(r["glucose_mM"]): (
            float(r["cell_number_fold_change"]),
            float(r["digitization_uncertainty_fold"]),
        )
        for r in read(PATH)
        if r["condition"] == "vehicle" and int(r["time_h"]) == 72
    }


def errors(p, y):
    return native([log2(v) for v in p], [log2(v) for v in y])


def evaluate(rows):
    data = observed()
    points, stats, uncertainty = [], [], []
    for tag in dict.fromkeys(r["scenario"] for r in rows):
        pp = {
            int(r["glucose"]): float(r["count_fold"])
            for r in rows
            if r["scenario"] == tag and float(r["time_h"]) == 72.0
        }
        if set(pp) != set(LEVELS) or set(pp) != set(data):
            raise ValueError("One endpoint per glucose level required")
        for kind in ("ratio", "fold"):
            glc = LEVELS[:2] if kind == "ratio" else LEVELS
            p = [pp[g] / (pp[25] if kind == "ratio" else 1.0) for g in glc]

            def values(d):
                return [d[g] / (d[25] if kind == "ratio" else 1.0) for g in glc]

            y = values({g: data[g][0] for g in data})
            for g, a, b in zip(glc, p, y, strict=True):
                points.append(
                    dict(
                        scenario=tag,
                        endpoint=kind,
                        glucose_mM=g,
                        predicted=a,
                        observed=b,
                        error_log2=log2(a / b),
                    )
                )
            for choice in product((-1, 0, 1), repeat=3):
                perturbed = {
                    g: data[g][0] + w * data[g][1] for g, w in zip(LEVELS, choice, strict=True)
                }
                v = values(perturbed)
                uncertainty.append(
                    dict(
                        scenario=tag,
                        endpoint=kind,
                        at_1=choice[0],
                        at_5=choice[1],
                        at_25=choice[2],
                        mae=errors(p, v)["mae"],
                    )
                )
            alt = [r["mae"] for r in uncertainty if r["scenario"] == tag and r["endpoint"] == kind]
            stats.append(
                dict(
                    scenario=tag,
                    endpoint=kind,
                    **errors(p, y),
                    read_min=min(alt),
                    read_max=max(alt),
                    equal_growth_mae=errors([1.0] * len(y), y)["mae"] if kind == "ratio" else None,
                )
            )
    return points, stats, uncertainty


def release(dest=DEST):
    m = json.loads((LOCK / "settings.json").read_text())
    f = LOCK / "predictions.csv"
    if digest(f) != m["sha256"]:
        raise ValueError("Frozen count trajectory changed")
    points, stats, choices = evaluate(read(f))
    for k, v in (("points", points), ("metrics", stats), ("reading", choices)):
        write(dest / (k + ".csv"), v)
    by = {
        (r["scenario"], r["at_1"], r["at_5"], r["at_25"]): r["mae"]
        for r in choices
        if r["endpoint"] == "ratio"
    }
    primary = m["primary"]
    diffs = [by[primary, *q] - by[m["baseline"], *q] for q in product((-1, 0, 1), repeat=3)]
    write_json(
        dest / "interpretation.json",
        dict(
            source=m["source"],
            readout=m["score"],
            primary=primary,
            baseline=m["baseline"],
            common_read_shift_range=[min(diffs), max(diffs)],
            caution="Only the 25 mM bar has a resolvable upper error cap. ±0.2 fold reading sensitivity "
            "on each bar is a grid of 27 coupled scenarios, not an interval for biological variation. "
            "The ratio interpretation requires a common count reference.",
            computation="A SciPy BDF difference-array warning occurred during the original 36 runs. "
            "All reported states were finite. refinement.csv compares the primary and reference predictions "
            "to BDF at 2e-9 and Radau at 2e-8 over the same scheduled exchanges.",
        ),
    )
    for r in stats:
        if r["endpoint"] == "ratio":
            print(
                r["scenario"],
                *(round(r[k], 4) for k in ("mae", "read_min", "read_max", "equal_growth_mae")),
            )
    print("paired shifts", min(diffs), max(diffs))


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
