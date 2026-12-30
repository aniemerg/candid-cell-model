"""CCL-2 glucose response after the observed 24 h count, before extracting later points.

No fit to this plate. Condition on count at the first reported time for each
arm independently, and score the relative response as well as count levels.
"""

from dataclasses import replace
from math import exp, log
from pathlib import Path
import sys

from runs.hela import adaptation, fuel, lower
from runs.hela.cell import Cell, CellConfig, Condition, s
from runs.hela.crowding import Limit
from .measures import DATA, OUT, FROZEN, digest, read, write, write_json

LOCK = FROZEN / "glucose_counts"
CORRECTED = FROZEN / "glucose_counts_corrected"
FIRST = "sci_2025_anchor_24h.csv"
BAR = "sci_2025_corrected_24h.csv"
SOURCE = DATA / "glucose_adaptation"
PRIMARY = "constant_72"
GLUCOSE = {"MC": 4500 / 180.156, "M2": 1000 / 180.156}
AFTER = (0, 24, 48, 72)
CASES = (
    "constant_72",
    "unrestricted",
    "density",
    "denser",
    "adaptive",
    "adaptive_free",
    "adaptive_dense",
    "buffered",
    "daily",
    "adapted_daily",
    "spent",
    "pyruvate",
    "low_seed",
    "high_seed",
    "no_q",
)


def standards():
    estimates = {
        x["law"]: float(x["parameter"])
        for x in read(OUT / "density" / "development.csv")
        if x["column"] == "mean" and int(x["through_h"]) == 72
    }
    return estimates["constant"], estimates["logistic"]


def setup(tag, n, glucose):
    k, ratio = standards()
    finite = tag != "buffered"
    cfg = fuel.responsive(
        CellConfig(
            well=s.Exposure(base_nm=0.0 if tag == "no_q" else 10.0, initial_cells=n, medium_ml=1.0),
            finite_glucose=finite,
            finite_organic_acids=finite,
        )
    )
    cond = Condition(
        glucose_mM=glucose, glutamine_mM=2.0, pyruvate_mM=1.0 if tag == "pyruvate" else 0.0
    )
    if tag in ("adaptive", "adaptive_free", "adaptive_dense", "adapted_daily"):
        cfg = replace(
            lower.storage_response(cfg, effectors=True), adaptation=adaptation.Parameters()
        )
    if tag in ("density", "denser", "adaptive_dense"):
        # Occupancy is unknown. Half the earlier carrying ratio approximates
        # a plate observed after one doubling at t=24 h, never a new fit.
        cfg = replace(cfg, growth_limit=Limit(ratio if tag == "density" else ratio / 2))
    elif tag not in ("unrestricted", "adaptive_free"):
        cfg = replace(cfg, growth_limit=Limit(basal_fraction=k / cfg.well.c.growth))
    return cfg, cond


def project(tag, medium, n24, read_error, rtol=2e-7):
    """The culture reference is 1 mL so the modeled cell count equals cells/mL."""
    n = n24 + {"low_seed": -read_error, "high_seed": read_error}.get(tag, 0.0)
    glucose = GLUCOSE[medium]
    if tag == "spent":
        # Prior day's use estimated from the 6b rate, only to bound the
        # nutrient environment. Start a new well at the measured count.
        cfg, u = setup(tag, n * exp(-24 * standards()[0]), glucose)
        v = Cell(cfg).integrate([0, 24], u, rtol=rtol).rows()[-1]
        cfg, u = setup(tag, n, v["glucose_mM"])
        u = replace(
            u,
            glutamine_mM=v["glutamine_mM"],
            lactate_mM=v["medium_lactate_mM"],
            pyruvate_mM=v["medium_pyruvate_mM"],
        )
    else:
        cfg, u = setup(tag, n, glucose)
    c = Cell(cfg)
    if tag in ("daily", "adapted_daily"):
        tr = c.integrate([0, 24], u, rtol=rtol)
        rows = tr.rows()
        for t in AFTER[2:]:
            tr = tr.continue_with([t], renew_carbon=True, rtol=rtol)
            rows.extend(tr.rows())
    else:
        rows = c.integrate(AFTER, u, rtol=rtol).rows()
    result = []
    for r in rows:
        out = dict(
            scenario=tag,
            medium=medium,
            time_h=24 + r["time_h"],
            cells_per_mL=r["cells"],
            relative=r["cells"] / n,
            start_per_mL=n,
            ATP_fmol=r["cyt_atp_fmol"] + r["matrix_atp_fmol"],
        )
        for name in (
            "glucose_mM",
            "glutamine_mM",
            "medium_lactate_mM",
            "medium_pyruvate_mM",
            "protein_pg",
            "translation_aa_s",
            "growth_h",
            "energy_charge",
            "min_energy_fmol",
            "min_metabolites_fmol",
            "energy_error_fmol",
            "nitrogen_error_pmol",
            "carbon_error_pmol",
            "gln_carbon_error_pmol",
            "translation_error_fmol",
            "protein_error_pg",
        ):
            out[name] = r[name]
        result.append(out)
    return result


def anchors(source=BAR):
    records = read(SOURCE / source)
    return {
        r["medium"]: (
            float(r["cell_concentration_cells_mL"]),
            float(r["digitization_uncertainty_cells_mL"]),
        )
        for r in records
    }


def forecast(folder=CORRECTED, source=BAR):
    data = []
    start = anchors(source)
    for tag in CASES:
        for m, (n, w) in start.items():
            runs = project(tag, m, n, w)
            data.extend(runs)
            print(
                tag,
                m,
                *[round(r["relative"], 4) for r in runs],
                round(runs[-1]["glucose_mM"], 2),
                flush=True,
            )
    for tag, rate in (
        ("fixed_24.67", log(2) / 24.67),
        ("fixed_6b", standards()[0]),
        ("static", 0.0),
    ):
        for m, (n, w) in start.items():
            for t in AFTER:
                data.append(
                    dict(
                        scenario=tag,
                        medium=m,
                        time_h=24 + t,
                        cells_per_mL=n * exp(rate * t),
                        relative=exp(rate * t),
                        start_per_mL=n,
                    )
                )
    write(folder / "predictions.csv", data)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.3390/sci7030105",
            role="Published qualitative direction and 24 h MC and M2 data available. "
            "Later quantitative counts at 48, 72 and 96 h held. This is conditional "
            "transfer to a different HeLa culture with an unusual starting imbalance.",
            primary=PRIMARY,
            baseline="unrestricted",
            null="fixed_6b",
            additional="fixed_24.67",
            context="HeLa CCL-2 DMEM with 2 mM glutamine and 10% FBS. Start each arm at its "
            "own measured 24 h concentration with fresh nominal nutrients in 1 mL. "
            "No further renewal in the primary case. Assume 10 nM free queuine. "
            "Growth-directed translation request from the independent MYPOP 6b constant "
            "fit after the fixed rate rival outperformed crowding in Fig 6c. No survival "
            "or cell-size effect on observed counts.",
            score="Equal weight mean absolute log2 error in cells/mL at six subsequent points. "
            "Native errors and normalized expansion MC/M2 contrast on log2 scale separately. "
            "A simple fixed-rate extrapolation predicts identical expansion. Do not "
            "attribute a contrast uniquely to glucose when 24 h counts differ.",
            sensitivity="Growth-density scenarios from 6b, other nutrient demand, optional "
            "pyruvate, daily carbon renewal, buffered medium, no q, inferred spent "
            "first day and uncertainty of the first marker, applied to both arms.",
            anchor_sha256=digest(SOURCE / source),
            anchor=source,
            correction="MC is a bar. Use its top, not its center. Initial lock remains in glucose_counts. "
            "An extractor saw some later pixel geometry. No later outcomes were delivered or used "
            "to alter growth, model parameters or the analysis before this amended forecast."
            if source == BAR
            else "Initial reading. Superseded.",
            prediction_sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else CORRECTED)
