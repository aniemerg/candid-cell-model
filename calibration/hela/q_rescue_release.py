"""Changes from q alone at fixed culture age. Keep the caption and Methods separate."""

import json
from pathlib import Path
import sys

from .measures import DATA, OUT, read, write, write_json, digest, native
from .q_rescue import CONDITIONS, LOCK
from .q_activity import DEST as FIT
from .langgut_release import evaluate

DEST = OUT / "q_rescue"
SRC = DATA / "langgut/fig2_digitized.csv"


def observed():
    return {
        r["condition"]: tuple(
            float(r[k]) / 100
            for k in ("estimate_percent", "sem_percent", "digitization_halfwidth_pp")
        )
        for r in read(SRC)
    }


def release(dest=DEST):
    p = LOCK / "predictions.csv"
    info = json.loads((LOCK / "settings.json").read_text())
    if (
        digest(p) != info["sha256"]
        or digest(FIT / "parameters.csv") != info["fitted_activity_sha256"]
    ):
        raise ValueError("Forecast or fitted activity changed")
    fig1, stats = evaluate(read(FIT / "traces.csv"))
    write(dest / "activity_points.csv", fig1)
    write(dest / "activity_metrics.csv", stats)
    data = observed()
    preds = read(p)
    points, scores = [], []
    for basis, tag in dict.fromkeys((r["protocol"], r["model"]) for r in preds):
        by = {
            r["condition"]: float(r["modified"])
            for r in preds
            if r["model"] == tag and r["protocol"] == basis
        }
        for endpoint, groups in (
            ("occupancy", CONDITIONS),
            ("delta", CONDITIONS[1:]),
            ("TPA", ["TPA"]),
        ):
            a, b = [], []
            for g in groups:
                pp = by[g] - (0 if endpoint == "occupancy" else by["q"])
                yy = data[g][0] - (0 if endpoint == "occupancy" else data["q"][0])
                a.append(pp)
                b.append(yy)
                points.append(
                    dict(
                        protocol=basis,
                        model=tag,
                        endpoint=endpoint,
                        condition=g,
                        observed=yy,
                        predicted=pp,
                        error=pp - yy,
                        sem=data[g][1] if endpoint == "occupancy" else None,
                        reading=data[g][2] + (0 if endpoint == "occupancy" else data["q"][2]),
                    )
                )
            scores.append(dict(protocol=basis, model=tag, endpoint=endpoint, **native(a, b)))
    write(dest / "points.csv", points)
    write(dest / "metrics.csv", scores)
    write_json(
        dest / "interpretation.json",
        dict(
            source=info["source"],
            role=info["role"],
            dose=info["protocol"],
            assay_sha256=digest(SRC),
            limit="Reading ranges add for contrasts. The published SEMs apply to the original bars only. "
            "Restoring the effective activity of fresh cultures is the same intervention for all four arms in the primary model, "
            "so differential agonist effects are outside its scope. Neither TPA action nor phosphorylation is measured by the model. "
            "Activity-only fitting still misses the free pool in Fig. 1 and is conditional on an uncertain amount-to-volume conversion.",
        ),
    )
    for r in scores:
        if r["endpoint"] == "TPA":
            print(r["protocol"], r["model"], round(r["mae"], 4))


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
