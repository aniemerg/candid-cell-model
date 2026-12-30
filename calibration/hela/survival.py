"""Conditional PI forecasts based on the late M2 count loss, before PI data."""

from dataclasses import replace
from pathlib import Path
from math import log
import sys

from runs.hela import survival as viab
from runs.hela.cell import Cell, CellConfig, Condition, s
from runs.hela import fuel, lower, adaptation
from runs.hela.crowding import Limit
from .measures import FROZEN, write, write_json, digest

LOCK = FROZEN / "survival"
BASIS = viab.LATE_DROP
CASES = (
    "late_loss",
    "no_loss",
    "tenth",
    "quarter",
    "slow_onset",
    "linear",
    "clearance",
    "crowded",
    "buffered",
    "sparse",
    "dense",
    "pyruvate",
    "low_store",
    "ref_glutamine",
)


def scenario(study, arm, tag, law=None):
    if law is None:
        h = {"no_loss": 0.0, "tenth": 0.1, "quarter": 0.25}.get(tag, 1.0) * BASIS
        law = viab.Parameters(
            stress_h=h,
            power=1.0 if tag == "linear" else 2.0,
            clearance_h=log(2) / 12 if tag == "clearance" else 0.0,
        )
    g = (0.0 if study == "ramirez" else 1.0) if arm == "limited" else 25.0
    batch = tag != "buffered"
    n = {"dense": 3.0e5, "sparse": 2.5e4}.get(tag, 1.0e5)
    cfg = fuel.responsive(
        CellConfig(
            well=s.Exposure(base_nm=0.0, initial_cells=n, medium_ml=1.0),
            finite_glucose=batch,
            finite_organic_acids=batch,
        )
    )
    cfg = replace(
        lower.storage_response(cfg, effectors=True),
        adaptation=adaptation.Parameters(hours=12.0 if tag == "slow_onset" else 4.0),
        survival=law,
    )
    if tag == "ref_glutamine":
        cfg = replace(cfg, fuel=replace(cfg.fuel, uptake_reference_mM=4.0))
    if tag == "low_store":
        cfg = replace(cfg, metabolism=replace(cfg.metabolism, initial_glycogen_pg=2.92))
    if tag == "crowded":
        cfg = replace(cfg, growth_limit=Limit(2.0))
    cond = Condition(glucose_mM=g, glutamine_mM=2.0, pyruvate_mM=1.0 if tag == "pyruvate" else 0.0)
    return cfg, cond


def simulate(study, arm, tag, law=None, rtol=2e-7):
    cfg, cond = scenario(study, arm, tag, law)
    if tag == "shared":
        from runs.hela.shared import configure

        cfg = configure(cfg)
    times = (0, 1, 4, 8, 12, 16, 20, 24)
    if study == "levy":
        times += (30, 36, 42, 48)
    c = Cell(cfg)
    x = []
    for r in c.integrate(times, cond, rtol=rtol).rows():
        z = dict(
            study=study,
            arm=arm,
            scenario=tag,
            time_h=r["time_h"],
            ATP_fmol=r["cyt_atp_fmol"] + r["matrix_atp_fmol"],
            relative_live=r["cells"] / cfg.well.initial_cells,
            stress_h=cfg.survival.stress_h,
            basal_h=cfg.survival.basal_h,
        )
        for k in (
            "PI_fraction",
            "cells",
            "analyzed_events",
            "retained_cells",
            "growth_h",
            "hazard_h",
            "adapted",
            "glucose_mM",
            "glutamine_mM",
            "energy_charge",
            "translation_aa_s",
            "protein_pg",
            "relative_protein_biomass",
            "population_error",
            "energy_error_fmol",
            "carbon_error_pmol",
            "gln_carbon_error_pmol",
            "glutamine_error_pmol",
            "nitrogen_error_pmol",
            "protein_error_pg",
            "well_error_pmol",
            "min_energy_fmol",
            "min_metabolites_fmol",
            *viab.NAMES,
        ):
            z[k] = r[k]
        x.append(z)
    return x


def forecast(dest=LOCK):
    rows = []
    for tag in CASES:
        for study in ("ramirez", "levy"):
            for arm in ("fed", "limited"):
                a = simulate(study, arm, tag)
                print(
                    tag,
                    study,
                    arm,
                    round(a[-1]["PI_fraction"], 5),
                    round(a[-1]["relative_live"], 3),
                    flush=True,
                )
                rows.extend(a)
    write(dest / "predictions.csv", rows)
    write_json(
        dest / "settings.json",
        dict(
            sources=[
                "https://doi.org/10.1074/jbc.M113.490581",
                "https://doi.org/10.1038/s41467-024-48386-y",
            ],
            role="Initial conditional PI forecast. Release Ramírez-Peinado Fig 1A/B vehicle 16 and "
            "24 h first. Keep Levy 48 h HeLa vehicle out of any subsequent fit. Source "
            "metadata known, no numerical PI outcome used. M2 count trajectory already development.",
            primary="late_loss",
            baseline="no_loss",
            design="Gross birth follows synthesis, separate viable loss proportional to squared "
            "nutrient response. Maximum log(440/53.6)/24 per hour from a different late "
            "count drop. No background death. Removed material is excluded from further "
            "catabolism. PI-positive events equal accumulated losses still recovered. "
            "No clearance except where specified. PI negative events are the live model cells. "
            "All cells exchange with a finite 1 mL bath. Medium changes not simulated.",
            assumptions="100000 cells/mL, no free q in dialyzed serum, 2 mM glutamine and no pyruvate. "
            "25 mM glucose control vs 0 mM Ramírez-Peinado or 1 mM Levy. The latter fed medium "
            "is approximate. Density, FBS, pyruvate, initial stores and collection are uncertain.",
            score="Mean absolute error of PI-positive fraction at observed times. Also report treatment "
            "difference, predicted viable cells and sensitivity to density and clearance. Do not "
            "use viable counts, cytotoxicity assay proxies or the initial inoculum as the denominator.",
            prediction_sha256=digest(dest / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
