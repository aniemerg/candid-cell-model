"""Langgut and Reisser, NAR 1995, Fig. 1, independent free-q and tRNA forecast.

A nominal extract concentration does not identify a compartment or a
recovery factor. Save the two concentration conventions before release.
"""

from dataclasses import replace
from pathlib import Path
import sys
from runs.hela.cell import Cell, CellConfig, Condition, s
from runs.hela import fuel
from runs.hela.context import WHOLE_CELL_PL
from runs.hela.preparations import PREPARATIONS
from .measures import FROZEN, digest, write, write_json

LOCK = FROZEN / "langgut"
T = (
    0.0,
    0.25,
    0.5,
    0.75,
    1.0,
    1.5,
    2.0,
    2.5,
    3.0,
    3.5,
    4.0,
    5.0,
    6.0,
    7.0,
    8.0,
    9.0,
    10.0,
    11.0,
    12.0,
    14.0,
    16.0,
    18.0,
    20.0,
    22.0,
    24.0,
    30.0,
    36.0,
    42.0,
    48.0,
    54.0,
    60.0,
    66.0,
    72.0,
    84.0,
    96.0,
)
TAGS = (
    "late",
    "reference",
    "pulse",
    "early",
    "common",
    "residual",
    "young",
    "old",
    "small_bath",
    "large_bath",
    "buffered",
)
PRIMARY = "late"


def design(tag, oxygen):
    preparation = tag if tag in PREPARATIONS else PRIMARY
    v = {"small_bath": 5.0, "large_bath": 20.0}.get(tag, 10.0)
    cfg = PREPARATIONS[preparation].configure(CellConfig(), cells=500000.0)
    cfg = fuel.responsive(
        replace(
            cfg,
            well=replace(cfg.well, base_nm=0.0, medium_ml=v),
            finite_glucose=tag != "buffered",
            finite_organic_acids=tag != "buffered",
        )
    )
    if tag == "residual":
        # Start the q-free period with 60% of each family modified.
        # Asp and Tyr are glycosylated. No free q at seeding.
        cfg = replace(cfg, start_fractions=(0.6,) * 4 + (0.0, 0.0))
    u = Condition(glucose_mM=1000 / 180.156, glutamine_mM=2.0, oxygen_mM=0.2 * oxygen / 21.0)
    return cfg, u


def simulate(tag, oxygen=21, *, rtol=2e-7):
    cfg, u = design(tag, oxygen)
    c = Cell(cfg)
    age = {"young": 24.0, "old": 72.0}.get(tag, 48.0)
    before = c.integrate([0.0, age], u, rtol=rtol)
    rows = []
    for arm in ("a", "b"):
        # A medium exchange before the q addition also refreshes glucose,
        # glutamine and organic acids. The initial bath contains no q/Q.
        tr = before.continue_with(
            [age + t for t in T], renew_carbon=arm == "a", add_q_nM=300.0, rtol=rtol
        )
        for r in tr.rows():
            frac = [r["fraction_" + g] for g in s.SPECIES]
            pool = sum(c.pools)
            free = r["cytosol_q_pmol"] * 1e6 / r["cells"]
            rows.append(
                dict(
                    scenario=tag,
                    oxygen=oxygen,
                    arm=arm,
                    time_h=r["time_h"] - age,
                    q_whole_nM=1000 * free / WHOLE_CELL_PL,
                    q_cyt_nM=1000 * r["q_uM"],
                    free_amol=free,
                    Q_fraction=sum(v * w for v, w in zip(frac, c.pools, strict=True)) / pool,
                    Q_equal=sum(frac) / 4.0,
                    Q_sites_amol=pool * c.context.cytosol_pl,
                    **{"fraction_" + g: v for g, v in zip(s.SPECIES, frac, strict=True)},
                    q_medium_nM=r["medium_q_pmol"] / cfg.well.medium_ml,
                    cells=r["cells"],
                    glucose_mM=r["glucose_mM"],
                    glutamine_mM=r["glutamine_mM"],
                    energy_charge=r["energy_charge"],
                    protein_pg=r["protein_pg"],
                    tgt_u=r["tgt_u"],
                    q_error_pmol=r["well_error_pmol"],
                    carbon_error_pmol=r["carbon_error_pmol"],
                    min_physical=r["min_physical"],
                )
            )
    return rows


def forecast(folder=LOCK):
    rows = []
    for o in (21, 7):
        for tag in TAGS if o == 21 else (PRIMARY, "reference", "pulse", "early", "residual"):
            batch = simulate(tag, o)
            print(
                o,
                tag,
                [
                    (r["arm"], round(r["q_whole_nM"], 2), round(r["Q_fraction"], 3))
                    for r in batch
                    if r["time_h"] == 4.0
                ],
            )
            rows += batch
    write(folder / "forecast.csv.gz", rows)
    write_json(
        folder / "settings.json",
        dict(
            study="https://doi.org/10.1093/nar/23.13.2488",
            section="Fig 1A/B HeLa S3, 300 nM free base, fresh and two-day-old MEM with 10% q-free horse serum.",
            role="Independent quantitative measurements. Investigator preparing the extraction saw a qualitative direction. "
            "The 1994 abstract on related conditions had been consulted in earlier work. "
            "Numeric values and outcomes for these experiments were not used to develop or choose the model.",
            primary=PRIMARY,
            oxygen_percent=21,
            condition="5e5 cells per dish, assume 10 mL and 48 h before dosing. No initial q, Q or modified tRNA. "
            "Assume 1 g/L glucose, 2 mM glutamine, no pyruvate. Both arms share 48 h of medium conditioning, "
            "arm a receives fresh carbon solutes and b keeps the conditioned medium. The carbon feed leaves the initially absent q/Q alone. "
            "The age and residual tRNA at dosing are uncertain. Only the existing respiratory O2 boundary scales to 7%. "
            "No extrapolation of the 1% induction program or explicit serum effects.",
            measurements="Compare protein-free extract to free cytosolic amount divided by assumed whole cell volume 2.425 pL. "
            "Secondary 0.94 pL cytosol. No adjustment for extraction recovery or extracellular carryover. "
            "Use the pool-weighted fraction carrying any Q modification over four tRNA families. Sugar-bearing forms included once. "
            "Assume equal accessibility per unmodified molecule in the ex vivo acceptance assay. Report equal-family sensitivity.",
            scoring="MAE in nM and fraction separately across all matched post-addition 21% observations per analyte. "
            "Also show each arm, time, 7% oxygen and whole-cell versus cytosol conversion. Use the original dose as a free-q equilibration rival and instant full modification for occupancy. "
            "Linearly interpolate inside the saved time grid only. Shared observations are not replicates.",
            variants="Late from the long-incubation dual-route fits. Reference, short-pulse, early and common preparations vary delivery, "
            "tRNA capacity and q return. Hold seeding fixed. Other variants change volume (5 or 20 mL), "
            "age at dose (24 or 72 h), buffering or assume 60% Q occupancy at seeding.",
            sha256=digest(folder / "forecast.csv.gz"),
        ),
    )


if __name__ == "__main__":
    forecast(Path(sys.argv[1]) if len(sys.argv) > 1 else LOCK)
