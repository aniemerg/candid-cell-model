"""Propagate the fitted density response into translation before Fig 6c."""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela.cell import Cell
from runs.hela.crowding import Limit
from .density import TIMES, cases
from .density_release import HERE, assay, compare
from .measures import FROZEN, digest, read, write, write_json

LOCK = FROZEN / "density_transfer"


def options():
    estimates = {
        (x["law"], int(x["through_h"])): float(x["parameter"])
        for x in read(HERE / "development.csv")
        if x["column"] == "mean"
    }
    cases_by_name = {tag: (cfg, u) for tag, cfg, u in cases()}
    p = estimates["logistic", 72]
    cfg, u = cases_by_name["responsive"]
    yield "unrestricted", cfg, u
    yield "density", replace(cfg, growth_limit=Limit(p)), u
    for ratio in (0.5, 2.0):
        yield f"capacity_{ratio:g}", replace(cfg, growth_limit=Limit(p * ratio)), u
    for end in (24, 36, 48, 72):
        b = estimates["constant", end] / cfg.well.c.growth
        yield f"constant_{end}", replace(cfg, growth_limit=Limit(basal_fraction=b)), u
        if end < 72:
            yield f"density_{end}", replace(cfg, growth_limit=Limit(estimates["logistic", end])), u
    for tag in ("batch_5.5", "batch_25", "batch_dense", "global_templates"):
        base, cond = cases_by_name[tag]
        yield tag, replace(base, growth_limit=Limit(p)), cond


def forecast(folder=LOCK):
    rows = []
    for name, cfg, u in options():
        c = Cell(cfg)
        tr = c.integrate(TIMES, u)
        for r in tr.rows():
            rows.append(
                dict(
                    scenario=name,
                    hours=r["time_h"],
                    ratio=r["cells"] / cfg.well.initial_cells,
                    growth_request_h=r["requested_growth_h"],
                    growth_h=r["growth_h"],
                    protein_pg=r["protein_pg"],
                    translation_aa_s=r["translation_aa_s"],
                    free_ribosomes=r["free_ribosomes"],
                    polysomes=r["polysomes"],
                    mRNA_copies=r["mRNA_copies"],
                    glucose_mM=r["glucose_mM"],
                    ATP_fmol=r["cyt_atp_fmol"] + r["matrix_atp_fmol"],
                    energy_error_fmol=r["energy_error_fmol"],
                    translation_error_fmol=r["translation_error_fmol"],
                    protein_error_pg=r["protein_error_pg"],
                    count_limit=cfg.growth_limit.carrying_ratio if cfg.growth_limit else None,
                )
            )
        print(name, round(rows[-1]["ratio"], 3), flush=True)
    write(folder / "predictions.csv", rows)
    rates, metrics, pts = compare(rows, assay())
    write(folder / "development_metrics.csv", metrics)
    write(folder / "development_points.csv", pts)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1038/s42003-026-10272-2",
            role="Within-study transfer, 6b untreated object counts to Fig 6c WT. "
            "No population data from 6c consulted. The text says WT and knockout growth "
            "are similar. No knockout modeling. 6c WT is a new panel, independence of "
            "derived samples and comparability of seeding unknown.",
            primary="density",
            rival="constant_72",
            baseline="unrestricted",
            condition="Assume WT inoculum occupies the same fraction of capacity and receives "
            "buffered 10 mM glucose plus 2 mM glutamine. Show halved/doubled capacity, medium "
            "and density sensitivities. Population ratio conditioned on each column at zero.",
            mechanism="Demand for growth-related RNA and initiation declines linearly with "
            "population relative to fitted capacity. Turnover replacement, occupied ribosomes, "
            "substrates and ATP constrain realized protein output. An independent executable "
            "constant-response rival uses the best fixed rate on the same development series.",
            score="Mean absolute log2 error at nonzero times, column-mean of baseline-normalized counts. "
            "Endpoints, individual-column errors and log-slopes as secondary summaries.",
            prediction_sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
