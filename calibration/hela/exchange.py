"""Predict glucose and lactate in the culture used to scale Gln transport.

Liu et al., doi 10.3390/ijms23020989 Fig 3, HeLa TKG0331 vehicle only.
Keep the per-cell denominator explicit when wells grow during collection.
"""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela import fuel, lower, adaptation
from runs.hela.cell import Cell, CellConfig, Condition, s
from runs.hela.crowding import Limit
from .measures import FROZEN, digest, write, write_json

LOCK = FROZEN / "exchange"
KEYS = dict(glucose="glucose_net_pmol", lactate="lactate_out_pmol", glutamine="glutamine_in_pmol")
TAGS = (
    "assay",
    "original",
    "adaptive",
    "buffered",
    "short_medium",
    "large_medium",
    "diluted",
    "2mM",
    "no_pyr",
    "slower",
    "crowded",
    "seed_doubled",
    "smaller",
    "large_store",
    "depleted_store",
)


def configuration(tag, oxygen):
    n = 5e5 if tag == "seed_doubled" else 2.5e5
    vol = {"short_medium": 5, "large_medium": 15}.get(tag, 10)
    scale = 0.8 if tag == "smaller" else 1.0
    cfg = fuel.responsive(
        CellConfig(
            well=s.Exposure(
                base_nm=10.0, initial_cells=n, medium_ml=vol, c=s.Context(size_scale=scale)
            ),
            finite_glucose=tag != "buffered",
            finite_organic_acids=tag != "buffered",
        )
    )
    if tag != "original":
        cfg = replace(cfg, fuel=replace(cfg.fuel, uptake_reference_mM=4.0))
    if tag == "adaptive":
        cfg = replace(
            lower.storage_response(cfg, effectors=True), adaptation=adaptation.Parameters()
        )
    if tag in ("large_store", "depleted_store"):
        cfg = replace(
            cfg,
            metabolism=replace(
                cfg.metabolism, initial_glycogen_pg=190.8 if tag == "large_store" else 2.92
            ),
        )
    if tag == "slower":
        cfg = replace(cfg, growth_limit=Limit(basal_fraction=0.022751205 / cfg.well.c.growth))
    if tag == "crowded":
        cfg = replace(cfg, growth_limit=Limit(11.13781396))
    dilute = 0.9 if tag == "diluted" else 1.0
    u = Condition(
        glucose_mM=1000 / 180.156 * dilute,
        glutamine_mM=(2 if tag == "2mM" else 4) * dilute,
        pyruvate_mM=(0 if tag == "no_pyr" else 1) * dilute,
        oxygen_mM=0.2 * oxygen / 21.0,
    )
    return cfg, u


def interval(tag, oxygen, first, last, n0):
    t = last["time_h"] - first["time_h"]
    average = n0 * (last["cell_hours"] - first["cell_hours"]) / t
    result = []
    for basis, n in (("mean", average), ("start", first["cells"]), ("end", last["cells"])):
        # pmol * 1e-3 nmol/pmol * 1e6 cells / n / minutes
        rates = {k: 1e3 * (last[v] - first[v]) / (60 * t * n) for k, v in KEYS.items()}
        result.append(
            dict(
                scenario=tag,
                oxygen_percent=oxygen,
                start_h=first["time_h"],
                end_h=last["time_h"],
                basis=basis,
                cells=n,
                **rates,
                lactate_per_glucose=rates["lactate"] / rates["glucose"],
                glutamine_per_glucose=rates["glutamine"] / rates["glucose"],
                glucose_remaining_mM=last["glucose_mM"],
                glutamine_remaining_mM=last["glutamine_mM"],
                lactate_end_mM=last["medium_lactate_mM"],
                protein_pg=last["protein_pg"],
                ATP_fmol=last["cyt_atp_fmol"] + last["matrix_atp_fmol"],
                error_pmol=last["carbon_error_pmol"],
                gln_error_pmol=last["gln_carbon_error_pmol"],
            )
        )
    return result


def simulate(tag, oxygen, rtol=2e-7):
    cfg, u = configuration(tag, oxygen)
    cell = Cell(cfg)
    n = cfg.well.initial_cells
    tr = cell.integrate([0.0, 24.0], u, rtol=rtol)
    a, b = tr.rows()
    rows = interval(tag, oxygen, a, b, n)
    for t in (48, 72):
        tr = tr.continue_with([t], renew_carbon=True, rtol=rtol)
        z = tr.rows()[-1]
        rows.extend(interval(tag, oxygen, b, z, n))
        b = z
    rows.extend(interval(tag, oxygen, a, b, n))
    return rows


def forecast(folder=LOCK):
    rows = []
    for tag in TAGS:
        for o in (21, 1):
            a = simulate(tag, o)
            rows.extend(a)
            print(tag, o, *(round(a[6][k], 4) for k in KEYS), flush=True)
    write(folder / "predictions.csv", rows)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.3390/ijms23020989",
            primary="assay",
            baseline="original",
            role="Fig 3d glutamine uptake already used for development. New links to Fig 3a "
            "and 3b untreated growth. Figures were available to the earlier 3d digitizer, "
            "so a partial within-study challenge. No new score for glutamine as independent evidence.",
            units="nmol per million cells per minute, net consumption of glucose and glutamine, "
            "net formation of lactate. Ratio lactate/glucose is secondary. Positive sign by convention.",
            score="Compare glucose and lactate separately for 21% O2 and 1% O2 control arms. "
            "Primary final day (48–72 h), cell-hours denominator. Show first, middle, three-day "
            "aggregate and endpoint-normalized rates. Inhibition or metformin not modeled.",
            model="Wako 041-29775 nominal 5.55 mM glucose, 1 mM pyruvate, 4 mM glutamine. "
            "Calibrate transporter capacity at 4 mM instead of assigning 0.90 to 2 mM. "
            "Approximate continuous 0.2 mM and 0.2/21 mM oxygen, no HIF response. "
            "Assume 250000 cells at the start of the challenge and 10 mL. Renew four carbon "
            "solutes daily, keep the q bath continuous. Plating, serum dilution, growth, "
            "medium volume and unknown sampling convention are explicit sensitivities.",
            prediction_sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
