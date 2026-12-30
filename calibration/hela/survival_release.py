"""Score one 48 h challenge without re-estimating death or clearance."""

import json
from pathlib import Path
from statistics import mean, stdev
import sys
from .survival_revision import LOCK, STAIN, ARMS, score, survival, PRIMARY
from .measures import OUT, read, write, write_json, digest

DEST = OUT / "survival"


def release(dest=DEST):
    observations = read(STAIN / "levy_2024_fig1b.csv")
    y = {}
    groups = []
    for arm, name in zip(ARMS, ("complete_vehicle", "starved_vehicle")):
        vals = [float(r["pi_positive_fraction"]) for r in observations if r["condition"] == name]
        y[arm, 48] = mean(vals)
        groups.append(dict(arm=arm, n=len(vals), mean=mean(vals), sd=stdev(vals)))
    all_rows = []
    for path in (survival.LOCK, LOCK):
        h = json.loads((path / "settings.json").read_text())
        if h["prediction_sha256"] != digest(path / "predictions.csv"):
            raise ValueError("Forecast changed")
        all_rows.extend(read(path / "predictions.csv"))
    summary, points = score(all_rows, y, "levy")
    write(dest / "observed.csv", groups)
    write(dest / "points.csv", points)
    write(dest / "metrics.csv", summary)
    write_json(
        dest / "context.json",
        dict(
            source=h["source"],
            role="Transfer after fitting only Ramírez-Peinado "
            "PI data. No estimate fitted using these readings. The two means each use three source values. "
            "Related readouts do not add experiments.",
            interpretation="Measured outcome is PI positivity of "
            "recovered events. 1 mM glucose, no added pyruvate, dialyzed FBS versus complete medium. "
            "The starting medium and seeding density are uncertain. The primary trajectory assumes "
            "100000 cells/mL, complete medium at 25 mM glucose and no loss of PI-positive events "
            "during collection. Dose availability, division and loss are coupled. Data at 48 h "
            "alone cannot identify clearance or the history of ATP starvation.",
            primary=PRIMARY,
            baseline="late_loss",
            null="no_loss",
        ),
    )
    for r in summary:
        if r["scenario"] in (
            PRIMARY,
            "no_loss",
            "late_loss",
            "clear_fit",
            "refit_sparse",
            "refit_dense",
            "refit_buffered",
        ):
            print(r["scenario"], *(round(r[k], 4) for k in ("mae", "fed", "limited")))


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
