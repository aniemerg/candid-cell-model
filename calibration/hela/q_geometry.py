"""Decompose the failure to transfer daily q effects into the spent medium.

Change counted density, growth request and metabolic regulation separately.
The plate geometry is unknown. A fitted dilution cannot stand in for a
measured cell-specific rate. All Hayes Fig 1 comparisons are development.
"""

from dataclasses import replace
from pathlib import Path
from math import log, exp
import sys

import numpy as np
from scipy.optimize import brentq
from runs.hela import q_oxygen, lower, adaptation
from runs.hela.crowding import Limit
from runs.hela.cell import Cell

from .q_fuel import DOSES, SEED, setup, record
from .q_fuel_release import observed, evaluate
from .measures import OUT, write, write_json

DEST = OUT / "q_geometry"


def growth_fit():
    counts, bars = observed()
    t = np.array([24 * (k[1] - 1) for k in counts])
    z = [
        log(float(r["million_cells_per_ml"]) / float(counts[k[0], 1]["million_cells_per_ml"]))
        for k, r in counts.items()
    ]
    k = np.dot(z, t) / (t @ t)
    n24 = np.mean([float(counts[d, 1]["million_cells_per_ml"]) * 1.0e6 for d in DOSES])
    return float(k), float(SEED["count"] * exp(24 * k) / n24)


def culture(tag, protocol, dose, volume=None):
    k, v = growth_fit()
    cfg, u = setup("reference", protocol, dose)
    if tag not in ("geometry", "initial"):
        cfg = replace(cfg, growth_limit=Limit(basal_fraction=k / cfg.well.c.growth))
    if tag not in ("slower", "initial"):
        cfg = replace(cfg, well=replace(cfg.well, medium_ml=volume or v))
    if tag not in ("geometry", "initial", "slower", "both"):
        cfg = replace(
            lower.storage_response(cfg, effectors=True),
            adaptation=adaptation.Parameters(),
            fuel=replace(cfg.fuel, uptake_reference_mM=4.0),
        )
    if tag in ("oxygen", "oxygen_only", "ldh", "scaled", "scaled_ldh", "slow_oxygen"):
        cfg = replace(cfg, q_respiration=q_oxygen.Parameters(scale_capacity=tag != "oxygen_only"))
    if tag == "slow_oxygen":
        cfg = replace(cfg, growth_limit=Limit(basal_fraction=0.5 * k / cfg.well.c.growth))
    if tag in ("ldh", "scaled_ldh") and dose == 0.0:
        # Measured E as an effective change to lysate activity transferred
        # to the intact cell. No change to LDHA or B mRNA or protein.
        _, bars = observed()
        a = float(bars[0, "E"]["mean"]) / float(bars[1000, "E"]["mean"])
        u = replace(u, activity=(("LDHA", a), ("LDHB", a)))
    c = Cell(cfg)
    result = []
    tr = c.integrate([0.0, 24.0], u)
    for d in range(1, 6 if protocol == "count" else 4):
        if d > 1:
            tr = tr.continue_with([24.0 * d], add_q_nM=dose)
        r = tr.rows()[-1]
        z = record(tag, protocol, dose, c, u, r)
        # Activity() reconstructs a lysate from total abundance, so the
        # multiplier on that assay must be applied explicitly once.
        if tag in ("ldh", "scaled_ldh") and dose == 0.0:
            z["LDH_nmol_min_mg"] *= a
        result.append(z)
    return result


def experiment(folder=DEST):
    k, v = growth_fit()
    print("driver", k, v, flush=True)
    runs = {}
    all_rows = []

    def sample(tag, protocols, vol=None):
        p = {}
        for protocol in protocols:
            for dose in DOSES:
                r = culture(tag, protocol, dose, vol)
                all_rows.extend(r)
                for z in r:
                    p[protocol, dose, z["hours"]] = z
                print(
                    tag,
                    protocol,
                    dose,
                    *(
                        round(r[-1][f], 3)
                        for f in ("fold", "glucose_mM", "medium_lactate_mM", "glutamine_mM")
                    ),
                    flush=True,
                )
        runs[tag] = p

    for tag in (
        "initial",
        "slower",
        "geometry",
        "both",
        "response",
        "oxygen_only",
        "oxygen",
        "ldh",
    ):
        sample(tag, SEED)
    sample("slow_oxygen", ("medium",))
    # Use one quantity from the supplemented arm only. Same effective
    # culture area and volume for both doses. Avoid an endpoint-specific
    # correction of time, metabolism or concentration.
    _, b = observed()
    target = float(b[1000, "F"]["mean"])
    evaluated = []

    def error(vol):
        row = culture("scaled", "medium", 1000.0, vol)[-1]
        evaluated.append(dict(mL_cm2=vol, glucose_mM=row["glucose_mM"]))
        return row["glucose_mM"] - target

    fitted = brentq(error, 0.2, 3.0, xtol=0.0005)
    for tag in ("scaled", "scaled_ldh"):
        sample(tag, ("medium",), fitted)
    write(folder / "volume.csv", evaluated)
    write(folder / "simulations.csv", all_rows)
    evaluate(runs, folder)
    write_json(
        folder / "context.json",
        dict(
            source="https://doi.org/10.3390/nu12030871",
            role="Post-release decomposition only",
            request_h=k,
            doubling_h=log(2) / k,
            apparent_volume_mL_cm2=v,
            glucose_fitted_volume_mL_cm2=fitted,
            fit="OLS of log count relative to day 1 through the origin across both arms, "
            "conditional volume from day 1 and nominal inoculum. No absolute seeding "
            "equivalence established. A single apparent volume fits remaining glucose "
            "only in the q+ arm. Other values use that same volume without rescaling.",
            meaning="A volume here can absorb failure of the model's cell-specific use, "
            "density or resuspension. It does not identify the real medium volume. "
            "No bicarbonate, pH, substrate loss in sterile medium, viability or death "
            "response. LDH multiplier is an assay-conditioned sensitivity. The "
            "extracellular concentration contrast is distinct from the flux contrast.",
            cases="initial reproduces the reference. Slower and geometry change one factor "
            "each, both combines them. Response changes demand plus the Gln reference. "
            "Oxygen_only changes q-linked coupling, oxygen also changes capacity. LDH "
            "transfers lysate activity. Scaled fits the single apparent volume.",
        ),
    )
    print("effective volume", fitted)


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
