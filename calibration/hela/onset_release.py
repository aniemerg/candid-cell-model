"""Score frozen onset predictions, preserving unsupported pairs and repeated controls."""

import json
from math import log2
from pathlib import Path
from statistics import mean, median
import sys

from runs.hela.hypoxia import GLYCOLYSIS
from .onset_transfer import LOCK, TAGS
from .measures import read, write, write_json, DATA, OUT, digest, native, fold

DEST = OUT / "onset"
OBS = DATA / "hypoxia_time" / "wang_fpkm.csv"
TIMES = (6, 12, 24)


def observations(path=OBS):
    obs = {}
    for r in read(path):
        g = r["gene"]
        for t in TIMES:
            if (g, t) in obs:
                raise ValueError(f"Duplicate {g} {t}")
            a, b = r["normoxia_fpkm"], r[f"hypoxia{t}h_fpkm"]
            obs[g, t] = float(b) / float(a) if a and b and min(float(a), float(b)) > 0 else None
    return obs


def evaluate(rows, obs):
    paired = []
    for r in rows:
        t = float(r["time_h"])
        if t not in TIMES:
            continue
        t = int(t)
        g = r["gene"]
        y = obs.get((g, t))
        v = float(r["mrna_ratio"])
        paired.append(
            dict(
                scenario=r["scenario"],
                gene=g,
                hours=t,
                glycolysis=int(g in GLYCOLYSIS),
                measured=y,
                predicted=v,
                residual_log2=log2(v / y) if y else None,
            )
        )
    return paired


def score(rows):
    detail, summary = [], []
    for tag in dict.fromkeys(r["scenario"] for r in rows):
        for panel in ("all", "glycolysis", "other"):
            group = [
                r
                for r in rows
                if r["scenario"] == tag
                and (panel == "all" or bool(r["glycolysis"]) == (panel == "glycolysis"))
            ]
            scored = []
            for t in TIMES:
                matched = [r for r in group if r["hours"] == t and r["measured"]]
                p = [r["predicted"] for r in matched]
                y = [r["measured"] for r in matched]
                err = [r["residual_log2"] for r in matched]
                m = median(err)
                stat = native([log2(v) for v in p], [log2(v) for v in y])
                stat.update(fold(p, y))
                scored.append(
                    dict(
                        scenario=tag,
                        panel=panel,
                        hours=t,
                        **stat,
                        centered_mae=mean(abs(v - m) for v in err),
                        no_change_mae=mean(abs(log2(v)) for v in y),
                    )
                )
            detail += scored
            summary.append(
                dict(
                    scenario=tag,
                    panel=panel,
                    n=sum(r["n"] for r in scored),
                    eligible=len(group),
                    **{
                        k: mean(r[k] for r in scored)
                        for k in ("mae", "bias", "centered_mae", "no_change_mae")
                    },
                )
            )
    return detail, summary


def release(dest=DEST):
    info = json.loads((LOCK / "settings.json").read_text())
    path = LOCK / "predictions.csv.gz"
    if (
        digest(path) != info["prediction_sha256"]
        or digest(OUT / "onset/fit.json") != info["training_sha256"]
    ):
        raise ValueError("Frozen predictions or development fit changed")
    obs = observations()
    points = evaluate(read(path), obs)
    points += [
        dict(
            r,
            scenario="constant",
            predicted=1.0,
            residual_log2=-log2(r["measured"]) if r["measured"] else None,
        )
        for r in points
        if r["scenario"] == "oxygen"
    ]
    detail, summary = score(points)
    if set(TAGS) != {r["scenario"] for r in summary if r["scenario"] != "constant"}:
        raise ValueError("Scenario mismatch")
    write(dest / "time_points.csv", points)
    write(dest / "time_metrics.csv", detail)
    write(dest / "time_summary.csv", summary)
    write_json(
        dest / "time_context.json",
        dict(
            forecast_sha256=digest(path),
            measurement_sha256=digest(OBS),
            study=info["study"],
            role=info["role"],
            readout=info["readout"],
            limitation="Same genes at all three times with one common denominator. "
            "The three single RNA samples do not establish sampling errors. Within-time median centering is a sensitivity that uses observations.",
        ),
    )
    for r in summary:
        if r["panel"] in ("all", "glycolysis"):
            print(
                r["scenario"],
                r["panel"],
                r["n"],
                *(round(r[k], 4) for k in ("mae", "bias", "centered_mae")),
            )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
