"""Can PI-calibrated loss also explain the M2 count drop?

Keep the earlier count release as development. Include a numerical
refinement for a high-loss culture with repeated q and Q additions.
"""

from dataclasses import replace
from pathlib import Path
import sys
from runs.hela.cell import Cell
from runs.hela.survival import calibrated
from .glucose_counts import anchors, GLUCOSE, setup
from .glucose_counts_release import compare, released
from .measures import OUT, write, write_json
from .survival import scenario

DEST = OUT / "viable_counts"


def simulate(medium, base, model, *, rtol=2e-7):
    n = anchors()[medium][0]
    cfg, u = setup(base, n, GLUCOSE[medium])
    if model == "shared":
        from runs.hela.shared import configure

        cfg = configure(cfg)
    elif model != "arrest":
        cfg = replace(cfg, survival=calibrated(model))
    data = []
    for r in Cell(cfg).integrate([0, 24, 48, 72], u, rtol=rtol).rows():
        data.append(
            dict(
                scenario=base + "_" + model,
                medium=medium,
                time_h=24 + r["time_h"],
                cells_per_mL=r["cells"],
                relative=r["cells"] / n,
                glucose_mM=r["glucose_mM"],
                glutamine_mM=r["glutamine_mM"],
                ATP_fmol=r["cyt_atp_fmol"] + r["matrix_atp_fmol"],
                PI_fraction=r.get("PI_fraction"),
                analyzed_events=r.get("analyzed_events"),
                growth_h=r["growth_h"],
                net_rate_h=r.get("net_count_rate_h", r["growth_h"]),
                carbon_error_pmol=r["carbon_error_pmol"],
                well_error_pmol=r["well_error_pmol"],
            )
        )
    return data


def refinement(tol):
    cfg, u = scenario("levy", "limited", "stain", calibrated())
    cfg = replace(cfg, well=replace(cfg.well, base_nm=10, nucleoside_nm=25))
    run = Cell(cfg).integrate(range(13), u, rtol=tol)
    rows = run.rows()
    for t in (12, 24, 36):
        run = run.continue_with(range(t + 1, t + 13), add_q_nM=10.0, add_Q_nM=25.0, rtol=tol)
        rows += run.rows()
    return rows


def experiment(dest=DEST):
    data = []
    for base in ("adaptive", "adaptive_free", "adaptive_dense"):
        for model in ("arrest", "stain", "late_loss", "clear_fit"):
            for m in GLUCOSE:
                data += simulate(m, base, model)
            print(base, model, round(data[-1]["cells_per_mL"]), flush=True)
    write(dest / "runs.csv", data)
    for tag, rows in zip(("points", "contrasts", "metrics"), compare(data, anchors(), released())):
        write(dest / (tag + ".csv"), rows)
    coarse, fine = refinement(2e-7), refinement(2e-9)
    keys = (
        "cells",
        "PI_fraction",
        "retained_cells",
        "glucose_mM",
        "glutamine_mM",
        "translation_aa_s",
        "cyt_atp_fmol",
        "fraction_His",
        "q_uM",
        "QMP_uM",
        "removed_q_pmol",
        "population_error",
        "well_error_pmol",
        "energy_error_fmol",
        "carbon_error_pmol",
        "gln_carbon_error_pmol",
        "nitrogen_error_pmol",
        "protein_error_pg",
        "min_energy_fmol",
        "min_metabolites_fmol",
        "min_physical",
    )
    diffs = []
    for k in keys:
        x, y = [[r[k] for r in series] for series in (coarse, fine)]
        diffs.append(
            dict(
                quantity=k,
                endpoint=x[-1],
                fine_endpoint=y[-1],
                max_difference=max(abs(i - j) for i, j in zip(x, y)),
                maximum_abs=max(map(abs, x)),
                fine_maximum_abs=max(map(abs, y)),
                minimum=min(x),
                fine_minimum=min(y),
            )
        )
    write(dest / "refinement.csv", diffs)
    write_json(
        dest / "context.json",
        dict(
            counts="Revisit CCL-2 MC and M2 after fitting loss only from the independent "
            "Ramírez-Peinado PI series. Accommodating death does not establish that "
            "the plotted counts are viable cells. The first loss scale came from M2. "
            "Use this as a diagnostic rather than external evidence.",
            refinement="BDF relative tolerance 2e-7 versus 2e-9, absolute tolerance ×0.001. "
            "Finite 1 mM glucose, 2 mM glutamine. Four additions every 12 h of 10 nM q "
            "and 25 nM Q. Double substrate stresses the accounting for all marks lost "
            "from live cells. Compare identical hourly read times to 48 h. This is a "
            "numerical exercise, not a published assay or a measurement of PI responses.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
