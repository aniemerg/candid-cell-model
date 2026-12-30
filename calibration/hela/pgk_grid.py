"""Can the intracellular fraction of assayed PGK explain upstream storage?"""

from dataclasses import replace
from pathlib import Path
import sys


from runs.hela.cell import Cell
from .pgk import options, NC, KD, TABLE, RESIDUAL, run
from .pgk_release import compare, observed
from .measures import OUT, write, write_json

DEST = OUT / "pgk_grid"
DOSE = 8.0
FRACTIONS = (
    1.0,
    0.5,
    0.2,
    0.1,
    0.07,
    0.05,
    0.04,
    0.03,
    0.025,
    0.02,
    0.0175,
    0.015,
    0.0125,
    0.01,
    0.0075,
    0.005,
)


def scenarios():
    p = options()
    for base in ("reference", "matched", "measured_Km"):
        for fraction in FRACTIONS:
            cfg = p[base]
            yield (
                f"{base}_{fraction:g}",
                base,
                replace(cfg, lower_path=replace(cfg.lower_path, pgk_fraction=fraction)),
            )


def series(name, cfg):
    c = Cell(cfg)
    data = []
    for cond, z in ((NC, 1.0), (KD, RESIDUAL)):
        data.extend(
            dict(scenario=name, glucose_mM=DOSE, condition=cond, **r)
            for r in run(c, DOSE, z, times=tuple(range(7)))
        )
    return c, data


def grid(dest=DEST, alternatives=scenarios):
    fit, skipped, allpoints = [], [], []
    obs = observed()
    for name, base, cfg in alternatives():
        try:
            cell, data = series(name, cfg)
        except (RuntimeError, ValueError) as e:
            skipped.append(dict(scenario=name, reason=str(e)))
            print(name, e, flush=True)
            continue
        summary, pts = compare(data, obs)
        allpoints.extend(pts)
        errors = {r["metric"]: r for r in summary}
        p = cell.met.path
        x = dict(
            scenario=name,
            prior=base,
            fraction=cfg.lower_path.pgk_fraction,
            GAPDH_required_fraction=p.gap_v * 60 / (0.25 * TABLE[NC, "GAPDH"]),
            BPG_uM=p.b0 * 1000,
            BPG_ratio=data[-1]["BPG"] / data[6]["BPG"],
            max_carbon_error_pmol=max(abs(r["carbon_error_pmol"]) for r in data),
        )
        for key in (
            "cumulative",
            "rates",
            "pool_ratio_core",
            "pool_ratio_all",
            "pool_mM_all",
            "upstream",
        ):
            x[key] = errors[key]["mae"]
            x[key + "_log2"] = errors[key]["mae_log2"]
        for r in pts:
            if r["measurement"] in ("pool_ratio", "activity_ratio"):
                x[r["analyte"]] = r["predicted"]
        # Upstream means each count once as a group. Do not trade off
        # increased rate error without showing it separately.
        x["relative_pair"] = (x["upstream_log2"] + x["rates_log2"]) / 2
        fit.append(x)
        print(
            name,
            *(
                round(x[k], 4)
                for k in ("rates", "pool_ratio_all", "upstream", "FBP", "GA3P", "relative_pair")
            ),
            flush=True,
        )
    write(dest / "grid.csv", fit)
    write(dest / "points.csv", allpoints)
    write_json(
        dest / "status.json",
        dict(
            source="https://doi.org/10.1074/jbc.RA119.012312",
            role="Jin Table 1 and Fig 8A development after release. 8 mM glucose at 6 h. "
            "Explore one PGK1-effective fraction. Report inferred GAPDH as fraction of lysate. "
            "Changing this fraction also re-solves reference BPG and GAPDH drive.",
            grid=list(FRACTIONS) if alternatives is scenarios else "see pfk_response.py",
            failed=skipped,
            relative_pair="Exploratory average of two absolute log2 errors. One for Fig 8A glucose "
            "and lactate relative rates, one for Table 1 FBP, GAP and DHAP ratios. Never an independent score.",
        ),
    )


if __name__ == "__main__":
    grid(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
