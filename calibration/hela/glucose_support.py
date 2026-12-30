"""Competing constraints on the same growth request, at unchanged net transport."""

from pathlib import Path
import sys
from runs.hela.glucose_transport import SUPPORT
from .glucose_entry import STUDIES, sample, summarize
from .measures import OUT, write, write_json

DEST = OUT / "glucose_support"


def experiment(dest=DEST):
    traces, points = [], []
    for tag in ("growth", "partial", "full"):
        for study in STUDIES:
            z, p = sample(tag, study)
            traces += z
            points += p
            print(tag, study, *(round(v["predicted"], 4) for v in p), flush=True)
    write(dest / "runs.csv", traces)
    write(dest / "points.csv", points)
    write(dest / "metrics.csv", summarize(points))
    write_json(
        dest / "basis.json",
        dict(
            source="https://doi.org/10.1111/febs.12864",
            procedure="Re-evaluate the four glucose_entry preparations. Retain net transport and PI-calibrated loss. "
            "Before allocating synthesis, limit nutrient-dependent growth by relative surface carrier occupancy. "
            "Apply the lower of this ceiling and the slow demand set by hexokinase occupancy. Replacing lost material remains possible.",
            primary="growth",
            response="Share chosen so that reference surface protein at 5 mM requests 68% of the 25 mM rate, from the abstracted 32% reduction in growth. "
            "This assumes a rate interpretation of an ambiguous growth endpoint. Depletion, enzyme turnover and energy balance are simulated. "
            "Other scenarios use half or all of growth as glucose-sensitive.",
            fractions={name: p.share for name, p in SUPPORT.items()},
            scope="Development only. Parameters reflect an external study, but the form and the four challenged preparations were selected after seeing the errors. "
            "No implication of a direct GLUT1 signaling mechanism. Scores in the same units as glucose_entry.",
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
