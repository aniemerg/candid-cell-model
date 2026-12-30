"""Reconstruct the separate clocks of Fig. 1 (Langgut & Reisser 1995).

Figure caption: two days in q-free medium, feed, then q immediately
or two days later. The Methods also say three days before condition a.
The first forecast represented time since feeding in b but missed two
days of culture age. Preserve those results. Calculate the literal
schedule in this second analysis. The results of Fig. 1 are development.
"""

from dataclasses import replace
from pathlib import Path
import sys

from runs.hela.cell import Cell, s
from runs.hela.context import WHOLE_CELL_PL
from .langgut import design
from .measures import OUT, write

DEST = OUT / "langgut"
SAMPLES = (
    0.0,
    0.25,
    0.5,
    0.75,
    1.0,
    1.5,
    2.0,
    3.0,
    4.0,
    6.0,
    8.0,
    12.0,
    16.0,
    24.0,
    36.0,
    48.0,
    60.0,
    72.0,
)


def prepare(tag, oxygen, rtol=2e-7):
    cfg, u = design(tag, oxygen)
    if tag == "shared":
        from runs.hela.shared import configure

        cfg = configure(cfg)
    c = Cell(cfg)
    pre = c.integrate((0.0, 48.0), u, rtol=rtol)
    old = pre.continue_with([96.0], renew_carbon=True, rtol=rtol)
    return dict(a=pre, b=old)


def dose(
    before,
    arm,
    tag,
    oxygen,
    *,
    samples=None,
    tgt=1.0,
    carrier=1.0,
    q_nM=300.0,
    rtol=2e-7,
    method="BDF",
):
    c = before.cell
    age = float(before.times[-1])
    times = samples or tuple(t for t in SAMPLES if arm == "a" or t <= 24.0)
    u = replace(before.inputs.condition, activity=(("QTRT1", tgt), ("SLC35F2", carrier)))
    run = before.continue_with(
        [age + t for t in times],
        condition=u,
        renew_carbon=arm == "a",
        add_q_nM=q_nM,
        rtol=rtol,
        method=method,
    )
    rows = []
    for r in run.rows():
        frac = [r["fraction_" + g] for g in s.SPECIES]
        free = r["cytosol_q_pmol"] * 1e6 / r["cells"]
        rows.append(
            dict(
                scenario=tag,
                oxygen=oxygen,
                arm=arm,
                time_h=r["time_h"] - age,
                dose_age_h=age,
                q_whole_nM=1000.0 * free / WHOLE_CELL_PL,
                q_cyt_nM=1000.0 * r["q_uM"],
                free_amol=free,
                Q_fraction=sum(v * w for v, w in zip(frac, c.pools, strict=True)) / sum(c.pools),
                Q_equal=sum(frac) / 4.0,
                **{"fraction_" + g: v for g, v in zip(s.SPECIES, frac, strict=True)},
                cells=r["cells"],
                q_medium_nM=r["medium_q_pmol"] / c.well.medium_ml,
                active_fraction=tgt,
                carrier_fraction=carrier,
                tgt_u=r["tgt_u"],
                active_tgt_u=tgt * r["tgt_u"],
                charge=r["energy_charge"],
                glucose_mM=r["glucose_mM"],
                glutamine_mM=r["glutamine_mM"],
                q_error_pmol=r["well_error_pmol"],
                min_physical=r["min_physical"],
                carbon_error_pmol=r["carbon_error_pmol"],
            )
        )
    return rows


def experiment(dest=DEST):
    rows = []
    for o in (21, 7):
        for tag in ("late", "reference", "pulse", "small_bath", "large_bath"):
            pre = prepare(tag, o)
            for arm in ("a", "b"):
                z = dose(pre[arm], arm, tag, o)
                rows += z
                r = next(r for r in z if r["time_h"] == 24)
                print(
                    o,
                    tag,
                    arm,
                    round(r["q_whole_nM"]),
                    round(r["Q_fraction"], 3),
                    round(r["cells"]),
                    flush=True,
                )
    write(dest / "reconstructed.csv", rows)


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
