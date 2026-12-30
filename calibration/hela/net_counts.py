"""Distinguish a fitted net population slope from gross production in fed cells.

Keep the original glucose_entry and glucose_support runs as a record.
Use the same density data and same PI hazard, with no extra parameter.
"""

from pathlib import Path
import sys
from runs.hela.survival import calibrated
from runs.hela.context import Context
from .glucose_counts import standards
from .glucose_entry import sample, summarize
from .measures import OUT, write, write_json

DEST = OUT / "net_counts"
TAGS = (
    "net_utilization",
    "net_growth",
    "net_partial",
    "net_full",
    "free_growth",
    "free_partial",
    "free_utilization",
)


def experiment(dest=DEST):
    data, points = [], []
    for tag in TAGS:
        for study in ("feeding", "counts"):
            z, p = sample(tag, study)
            data += z
            points += p
            print(tag, study, *(round(v["predicted"], 4) for v in p), flush=True)
    write(dest / "runs.csv", data)
    write(dest / "points.csv", points)
    write(dest / "metrics.csv", summarize(points))
    write_json(
        dest / "mapping.json",
        dict(
            source="https://doi.org/10.1038/s42003-026-10272-2",
            loss_source="https://doi.org/10.1074/jbc.M113.490581",
            fed_net_per_h=standards()[0],
            basal_loss_per_h=calibrated().basal_h,
            fed_gross_per_h=standards()[0] + calibrated().basal_h,
            unconstrained_reference_per_h=Context().growth,
            interpretation="If the 72 h image count measures the net increase of live cells, the gross production request should include replacement for the assumed basal hazard. "
            "Compensate for that hazard once. Retain nutrient-dependent arrest and all additional loss. The two source studies differ in cell preparation. "
            "This is a conditional mapping. The original growth limit remains available as a cap unrelated to net counts.",
            scenarios="Net uses the net-derived gross request. Free uses the reference synthesis program. "
            "Utilization retains the earlier HK response only. Growth, partial and full additionally limit the growth request by available glucose carrier occupancy. "
            "These diagnostics are retrospective. No change to the earlier staining simulations, which used no fitted count cap.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
