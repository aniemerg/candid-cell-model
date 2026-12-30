"""Independent trypan-blue viable cell response to glucose at 72 h.

Singh et al. Oncogene 2020 doi:10.1038/s41388-019-0975-3 Fig 4A.
Vehicle only. One-point comparison over media. Density and the precise
normalization are unknown, so prioritize ratios between glucose arms.
"""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela.cell import Cell
from runs.hela.survival import calibrated
from runs.hela.crowding import Limit
from .glucose_counts import setup, standards
from .measures import FROZEN, write, write_json, digest

LOCK = FROZEN / "singh"
LEVELS = (1, 5, 25)
TAGS = (
    "stain",
    "arrest",
    "constant",
    "large",
    "sparse",
    "dense",
    "uncrowded",
    "room",
    "pyruvate",
    "high_gln",
    "no_feed",
    "late_loss",
)


def configuration(tag, glucose):
    if tag not in TAGS:
        raise ValueError(tag)
    n = {"sparse": 10000.0, "dense": 2.0e5}.get(tag, 5.0e4)
    volume = 10.0 if tag == "large" else 10.0 / 6.0
    base = {"constant": "constant_72", "uncrowded": "adaptive_free"}.get(tag, "adaptive")
    cfg, u = setup(base, n, glucose)
    cfg = replace(cfg, well=replace(cfg.well, base_nm=0.0, medium_ml=volume))
    if tag not in ("arrest", "constant"):
        cfg = replace(cfg, survival=calibrated("late_loss" if tag == "late_loss" else "stain"))
    if tag == "room":
        cfg = replace(cfg, growth_limit=Limit(carrying_ratio=standards()[1]))
    if tag == "pyruvate":
        u = replace(u, pyruvate_mM=1.0)
    if tag == "high_gln":
        u = replace(u, glutamine_mM=4.0)
    return cfg, u


def simulate(tag, glucose, rtol=2e-7, *, method="BDF"):
    cfg, u = configuration("stain" if tag == "shared" else tag, glucose)
    if tag == "shared":
        from runs.hela.shared import configure

        cfg = configure(cfg)
    cell = Cell(cfg)
    run = cell.integrate((0, 8, 16), u, rtol=rtol, method=method)
    rows = run.rows()
    for start in (16, 32, 48, 64):
        hours = [start + 8] + ([start + 16] if start < 64 else [])
        run = run.continue_with(hours, renew_carbon=tag != "no_feed", rtol=rtol, method=method)
        rows += run.rows()
    seed = cfg.well.initial_cells
    return [
        dict(
            scenario=tag,
            glucose=glucose,
            time_h=r["time_h"],
            count_fold=r["cells"] / seed,
            seed=seed,
            mL=cfg.well.medium_ml,
            cells=r["cells"],
            glucose_mM=r["glucose_mM"],
            glutamine_mM=r["glutamine_mM"],
            growth_h=r["growth_h"],
            net_h=r.get("net_count_rate_h", r["growth_h"]),
            depleted=r.get("adapted"),
            carbon_error_pmol=r["carbon_error_pmol"],
            gln_error_pmol=r["gln_carbon_error_pmol"],
            energy_error_fmol=r["energy_error_fmol"],
            q_error_pmol=r["well_error_pmol"],
        )
        for r in rows
    ]


def forecast(folder=LOCK):
    rows = []
    for tag in TAGS:
        group = [r for g in LEVELS for r in simulate(tag, g)]
        print(tag, *(round(float(r["count_fold"]), 3) for r in group if r["time_h"] == 72))
        rows += group
    write(folder / "predictions.csv", rows)
    write_json(
        folder / "settings.json",
        dict(
            source="https://doi.org/10.1038/s41388-019-0975-3",
            assay="Fig 4A, 72 h HeLa trypan-blue live counts. Vehicle, DMEM with dialyzed serum, 1, 5 or 25 mM glucose. Feed every 16 h.",
            stage="Separate HeLa study. Methods and glucose arms known, vehicle response held until after commit.",
            primary="stain",
            baseline="constant",
            assumptions="Per-well seeding unknown, use 50000 cells, assume 10 mL distributed over a 6-well plate. "
            "Sustained 2 mM Gln supply at each feed, no pyruvate or q supplementation. All arms use the same starting cell. "
            "Request the slower 72 h count-based growth rate, coupled to nutrient adaptation and fitted mortality. "
            "Use changes in living cells only. Medium exchanges replace soluble carbon every 16 h, preserve cell material and retain dead cells in the bookkeeping.",
            alternatives="Constant requests the slower growth rate without stress adaptation or mortality. Arrest includes adaptation only. "
            "Vary starting count, medium volume, density limitation, supply, omission of all feeds and mortality scale.",
            score="Mean absolute log2 error for two ratios to the 25 mM arm. Comparison removes any common normalization. "
            "Secondary comparison on all 3 fold levels assumes a common initial count denominator. No new scale fit. "
            "Show no differential growth (ratio 1) as a separate alternative.",
            sha256=digest(folder / "predictions.csv"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
