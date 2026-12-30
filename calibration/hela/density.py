"""Freeze the HeLa object-count trajectory before extracting Fig 6b."""

from dataclasses import replace
import math

from runs.hela import fuel
from runs.hela.cell import Cell, CellConfig, Condition, s
from .measures import FROZEN, digest, write, write_json

LOCK = FROZEN / "density"
TIMES = tuple(range(0, 73, 6))


def cases():
    for name, glc, batch, n in (
        ("responsive", 10.0, False, 50000),
        ("buffered_5.5", 5.5, False, 50000),
        ("buffered_25", 25.0, False, 50000),
        ("batch_5.5", 5.5, True, 50000),
        ("batch_10", 10.0, True, 50000),
        ("batch_25", 25.0, True, 50000),
        ("batch_dense", 10.0, True, 200000),
        ("batch_sparse", 10.0, True, 10000),
        ("base", 10.0, False, 50000),
        ("unmodified", 10.0, False, 50000),
        ("global_templates", 10.0, False, 50000),
    ):
        q = 0.0 if name == "unmodified" else 10.0
        cfg = CellConfig(
            well=s.Exposure(base_nm=q, medium_ml=1.0, initial_cells=float(n)),
            finite_glucose=batch,
            finite_organic_acids=batch,
        )
        if name != "base":
            cfg = fuel.responsive(cfg)
        if name == "global_templates":
            cfg = replace(cfg, translation=replace(cfg.translation, template_prior="global"))
        yield name, cfg, Condition(glucose_mM=glc, glutamine_mM=2.0)


def forecast(folder=LOCK):
    predictions = []
    for name, cfg, u in cases():
        cell = Cell(cfg)
        tr = cell.integrate(TIMES, u)
        for v in tr.rows():
            predictions.append(
                dict(
                    scenario=name,
                    hours=v["time_h"],
                    ratio=v["cells"] / cfg.well.initial_cells,
                    cells=v["cells"],
                    initial_cells=cfg.well.initial_cells,
                    protein_pg=v["protein_pg"],
                    relative_biomass=v["relative_protein_biomass"],
                    growth_h=v["growth_h"],
                    glucose_mM=v["glucose_mM"],
                    glutamine_mM=v.get("glutamine_mM"),
                    ATP_fmol=v["cyt_atp_fmol"] + v["matrix_atp_fmol"],
                    translation_aa_s=v["translation_aa_s"],
                )
            )
        print(name, round(predictions[-1]["ratio"], 3), flush=True)
    for name, k in (("baseline", math.log(2) / 24.67), ("microcarrier", 0.027), ("static", 0.0)):
        for t in TIMES:
            predictions.append(dict(scenario=name, hours=t, ratio=math.exp(k * t), growth_h=k))
    write(folder / "predictions.csv", predictions)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1038/s42003-026-10272-2",
            target="Supplementary Data 2 Fig 6b, HeLa FUCCI untreated only, 0–72 h every 6 h. Fig 6c WT remains held.",
            exposure="Time and condition labels known only. No numerical growth data from this experiment used.",
            primary="responsive",
            baseline="baseline",
            protocol="Unknown volume, seeding density and small metabolites. Normalize each well to its "
            "initial count. Default buffered 10 mM glucose, 2 mM glutamine, 50k cells in 1 mL, initial "
            "free q 10 nM, zero modified tRNA. Explicit medium and density alternatives. "
            "No death or carrying capacity. Counts treated as abundance, not projected area.",
            metrics="MAE log2 of predicted vs mean of per-well normalized counts after initial. "
            "Also log-linear slopes with free intercept through 48 and 72 h, endpoint errors, "
            "per-well variation. Separate the basal 24.67 h prior, the known attached microcarrier "
            "0.027/h, and constant abundance. Use actual times if sheet spacing differs.",
            prediction_sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast()
