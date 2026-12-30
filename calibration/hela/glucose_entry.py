"""Replace net glucose entry by a carrier with measured kinetics.

Run the same cell at three glucose concentrations with documented medium
replacement (Singh 4A), in a second cell-count experiment (CCL-2
Fig 1, assuming no replacement), and the two PI staining preparations.
All outcomes in this file have been seen. Keep the four denominators.
"""

from dataclasses import replace
from math import log2
from pathlib import Path
from statistics import mean, stdev
import sys

from runs.hela.cell import Cell
from runs.hela.crowding import Limit
from runs.hela.glucose_transport import CASES, SUPPORT
from runs.hela.survival import calibrated
from . import singh, singh_release, survival, survival_revision, glucose_counts
from .glucose_counts_release import released
from .ledger import subset
from .measures import OUT, write, write_json

DEST = OUT / "glucose_entry"
VARIANTS = ("utilization", *CASES)
STUDIES = ("feeding", "counts", "levy", "ramirez")


def change(cfg, tag):
    if tag.startswith(("net_", "free_")):
        schedule, tag = tag.split("_", 1)
        if cfg.growth_limit is not None:
            rate = glucose_counts.standards()[0]
            cfg = replace(
                cfg,
                growth_limit=Limit.from_net(rate, cfg.well.c.growth, cfg.survival)
                if schedule == "net"
                else None,
            )
    if tag == "utilization":
        return cfg
    if tag in SUPPORT:
        return replace(cfg, glucose_support=SUPPORT[tag])
    return replace(cfg, glucose_carrier=CASES[tag])


def condition(study, arm):
    if study == "feeding":
        return singh.configuration("stain", arm)
    if study == "counts":
        start = glucose_counts.anchors()[arm][0]
        cfg, u = glucose_counts.setup("adaptive", start, glucose_counts.GLUCOSE[arm])
        return replace(cfg, survival=calibrated()), u
    return survival.scenario(study, arm, "stain", calibrated())


def simulate(tag, study, arm, *, rtol=2e-7):
    cfg, u = condition(study, arm)
    c = Cell(change(cfg, tag))
    last = {"feeding": 72, "counts": 72, "levy": 48, "ramirez": 24}[study]
    step = 16 if study == "feeding" else last
    z = []
    for begin in range(0, last, step):
        end = min(last, begin + step)
        times = list(range(begin + 4, end + 1, 4))
        if not begin:
            run = c.integrate([0, 1, *times], u, rtol=rtol)
        else:
            run = run.continue_with(times, renew_carbon=True, rtol=rtol)
        for r in run.rows():
            z.append(
                dict(
                    scenario=tag,
                    study=study,
                    arm=arm,
                    time_h=r["time_h"] + (24 if study == "counts" else 0),
                    cells=r["cells"],
                    fold=r["cells"] / cfg.well.initial_cells,
                    PI_fraction=r["PI_fraction"],
                    glucose_mM=r["glucose_mM"],
                    glutamine_mM=r["glutamine_mM"],
                    cell_glucose_mM=r["free_glucose_fmol"]
                    / (cfg.energy.cell_pl * (1 - cfg.energy.matrix_volume_fraction)),
                    glucose_net_fmol_h=r["glucose_in_fmol_h"],
                    inward_fmol_h=r["glucose_inward_fmol_h"],
                    outward_fmol_h=r["glucose_outward_fmol_h"],
                    energy_charge=r["energy_charge"],
                    adapted=r["adapted"],
                    requested_growth_h=r["requested_growth_h"],
                    growth_h=r["growth_h"],
                    hazard_h=r["hazard_h"],
                    net_count_rate_h=r["net_count_rate_h"],
                    protein_pg=r["protein_pg"],
                    ATP_fmol=r["cyt_atp_fmol"] + r["matrix_atp_fmol"],
                    glycogen_pg=r["glycogen_pg"],
                    translation_aa_s=r["translation_aa_s"],
                    carbon_error_pmol=r["carbon_error_pmol"],
                    energy_error_fmol=r["energy_error_fmol"],
                    population_error=r["population_error"],
                    min_metabolites_fmol=r["min_metabolites_fmol"],
                    min_energy_fmol=r["min_energy_fmol"],
                    min_physical=r["min_physical"],
                )
            )
    return z


def sample(tag, study, *, rtol=2e-7):
    levels = {"feeding": singh.LEVELS, "counts": tuple(glucose_counts.GLUCOSE)}.get(
        study, ("fed", "limited")
    )
    traces = [r for arm in levels for r in simulate(tag, study, arm, rtol=rtol)]
    by = {(r["arm"], r["time_h"]): r for r in traces}
    points = []

    def add(endpoint, arm, t, obs, pred, width=None):
        err = log2(pred / obs) if endpoint in ("ratio", "fold", "counts") else pred - obs
        points.append(
            dict(
                scenario=tag,
                study=study,
                endpoint=endpoint,
                arm=arm,
                time_h=t,
                observed=obs,
                predicted=pred,
                error=err,
                halfwidth=width,
            )
        )

    if study == "feeding":
        y = singh_release.observed()
        for g in levels:
            p = by[g, 72]["fold"]
            add("fold", g, 72, y[g][0], p, y[g][1])
            if g != 25:
                add("ratio", g, 72, y[g][0] / y[25][0], p / by[25, 72]["fold"])
    elif study == "counts":
        truth = released()
        for m in levels:
            for t in (48, 72, 96):
                y, w = truth[m, t]
                add("counts", m, t, y, by[m, t]["cells"], w)
    else:
        for i, m in enumerate(levels):
            if study == "levy":
                cond = ("complete_vehicle", "starved_vehicle")[i]
                yy = [
                    float(r["pi_positive_fraction"])
                    for r in subset("data/survival/levy_2024_fig1b", condition=cond)
                ]
                add("levy", m, 48, mean(yy), by[m, 48]["PI_fraction"], stdev(yy))
            else:
                for t in (16, 24):
                    add("ramirez", m, t, survival_revision.ramirez()[m, t], by[m, t]["PI_fraction"])
    return traces, points


def summarize(points):
    out = []
    for tag, endpoint in dict.fromkeys((r["scenario"], r["endpoint"]) for r in points):
        z = [r["error"] for r in points if r["scenario"] == tag and r["endpoint"] == endpoint]
        out.append(
            dict(
                scenario=tag,
                endpoint=endpoint,
                n=len(z),
                mae=mean(map(abs, z)),
                bias=mean(z),
                worst=max(map(abs, z)),
            )
        )
    return out


def experiment(dest=DEST, variants=VARIANTS):
    traces, points = [], []
    for tag in variants:
        for study in STUDIES:
            z, p = sample(tag, study)
            traces += z
            points += p
            print(tag, study, *(round(v["predicted"], 4) for v in p), flush=True)
        write(dest / "runs.csv", traces)
        write(dest / "points.csv", points)
        write(dest / "metrics.csv", summarize(points))
    write_json(
        dest / "basis.json",
        dict(
            development="Singh vehicle 72 h after 16 h feeds. Preserve the 25 mM denominator, measured all arms. "
            "CCL-2 starts from the respective observed 24 h concentrations. No feeding assumed. "
            "Levy 48 h PI and Ramirez-Peinado 16–24 h PI use unchanged recovery, exposure and loss parameters.",
            reference="Original effective uptake with reversible linear efflux, adapted glycolysis and PI-linked loss.",
            source="https://doi.org/10.1111/febs.12864",
            measured="Total HeLa GLUT capacity 23 nmol/min/mg, outside half response 7 mM, reverse 10 mM, 250 pg reference protein. "
            "Matched adjusts Vmax to preserve the original 10 mM net uptake at the fed intracellular glucose reference. "
            "Both propagate surface protein and ATP feedback. Other observed preparations and a ±1 SD activity range are sensitivities.",
            units="Log2 residual on cell counts and expansion ratios, linear residual in PI-positive fraction.",
            scope="Earlier measurements motivated this challenge. Do not infer a unique regulator of growth or assume identical carrier abundance in these studies.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
