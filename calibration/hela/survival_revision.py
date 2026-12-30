"""Fit two apparent PI transition rates and reserve a different preparation."""

import json
from math import log
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares
from runs.hela.cell import Cell
from . import survival
from .measures import FROZEN, DATA, digest, native, write, read, write_json

LOCK = FROZEN / "survival_revision"
STAIN = DATA / "survival"
PRIMARY = "stain"
ARMS = ("fed", "limited")


def ramirez():
    return {
        ("limited" if float(r["glucose_mM"]) == 0 else "fed", int(r["time_h"])): float(
            r["pi_positive_fraction"]
        )
        for r in read(STAIN / "ramirez_peinado_2013_fig1ab.csv")
    }


def score(rows, truth, study):
    metrics, points = [], []
    for tag in dict.fromkeys(r["scenario"] for r in rows):
        p = {
            (r["arm"], int(float(r["time_h"]))): float(r["PI_fraction"])
            for r in rows
            if r["study"] == study and r["scenario"] == tag
        }
        if not p:
            continue
        for (arm, t), y in truth.items():
            points.append(
                dict(
                    scenario=tag,
                    arm=arm,
                    time_h=t,
                    predicted=p[arm, t],
                    observed=y,
                    error=p[arm, t] - y,
                )
            )
        a = sorted({t for k, t in truth})
        ydiff = [truth["limited", t] - truth["fed", t] for t in a]
        pdiff = [p["limited", t] - p["fed", t] for t in a]
        metrics.append(
            dict(
                scenario=tag,
                **native([p[k] for k in truth], list(truth.values())),
                treatment_mae=native(pdiff, ydiff)["mae"],
                fed=p["fed", a[-1]],
                limited=p["limited", a[-1]],
            )
        )
    return metrics, points


def histories():
    reference = {}
    # First freeze the gross growth and adaptation histories for fitting.
    # Fresh simulations with the changed live population follow the fit.
    t = np.linspace(0, 24, 97)
    for arm in ARMS:
        cfg, u = survival.scenario("ramirez", arm, "no_loss")
        runs = Cell(cfg).integrate(t, u).rows()

        def mean(name):
            x = np.array([r[name] for r in runs])
            return 0.5 * (x[1:] + x[:-1])

        reference[arm] = mean("growth_h"), mean("adapted")
    return reference


def fit(history, y, *, times=(16, 24), clear=0.0, power=2.0):
    def residual(x):
        out = []
        for arm, (g, v) in history.items():
            hazard = x[0] + x[1] * v**power
            # z = retained dead / live, z' = hazard - (g - hazard + clear)*z.
            # Integrate with midpoint rates on each 15 minute subinterval.
            rate = g - hazard + clear
            step = np.exp(-rate * 0.25)
            add = hazard * np.divide(
                -np.expm1(-rate * 0.25), rate, out=np.full_like(rate, 0.25), where=rate != 0
            )
            z = 0.0
            for j, (a, b) in enumerate(zip(step, add), 1):
                z = z * a + b
                if j / 4 in times:
                    out.append(z / (1 + z) - y[arm, int(j / 4)])
        return out

    est = least_squares(residual, [0.002, 0.03], bounds=(0.0, np.inf))
    if not est.success:
        raise ValueError(est.message)
    return survival.viab.Parameters(
        stress_h=est.x[1], basal_h=est.x[0], clearance_h=clear, power=power
    )


def forecast(folder=LOCK):
    first = survival.LOCK
    source = first / "predictions.csv"
    if digest(source) != json.loads((first / "settings.json").read_text())["prediction_sha256"]:
        raise ValueError("Check original forecasts")
    y = ramirez()
    h = histories()
    fitted = {
        PRIMARY: fit(h, y),
        "first": fit(h, y, times=(16,)),
        "last": fit(h, y, times=(24,)),
        "linear_fit": fit(h, y, power=1.0),
        "clear_fit": fit(h, y, clear=log(2) / 12),
    }
    reductions = read(source)
    trials = []
    for tag, law in fitted.items():
        print(tag, law, flush=True)
        for study in ("ramirez", "levy"):
            for arm in ARMS:
                trials.extend(survival.simulate(study, arm, tag, law))
    for tag in ("dense", "sparse", "low_store", "crowded", "buffered", "ref_glutamine", "pyruvate"):
        for arm in ARMS:
            z = survival.simulate("levy", arm, tag, fitted[PRIMARY])
            trials.extend(dict(r, scenario="refit_" + tag) for r in z)
    write(folder / "predictions.csv", trials)
    m, pts = score(reductions + trials, y, "ramirez")
    write(folder / "development.csv", m)
    write(folder / "points.csv", pts)
    for r in m:
        if r["scenario"] in ("late_loss", "no_loss", PRIMARY):
            print(r["scenario"], r["mae"], r["fed"], r["limited"])
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1038/s41467-024-48386-y",
            role="Fit Ramírez-Peinado Fig 1A/B. Hold Levy HeLa 48 h vehicle outcome. "
            "Same scenario assumptions as the original freeze. No use of Levy PI values.",
            primary=PRIMARY,
            baseline="late_loss",
            null="no_loss",
            estimates={k: vars(v) for k, v in fitted.items()},
            procedure="Least squares on fractions of recovered events at 16 and 24 h. "
            "Effective basal and stress rates per hour, clearance zero and power 2. Fit "
            "uses fixed no-loss growth and adaptation on a 15 min grid then reruns the "
            "coupled culture with depletion, living count and removed material. "
            "Alternate kinetics and timing fits show sensitivity.",
            interpretation="These data do not separate initial PI staining, delay, clearance, "
            "floating-cell recovery and a true hazard. The count-based first scenario uses "
            "the observed M2 72–96 h count drop and need not hold in another experiment.",
            score="Absolute error on two PI fractions and separately on their difference. "
            "Replicates summarized once per arm. No inhibitor conditions.",
            prediction_sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
