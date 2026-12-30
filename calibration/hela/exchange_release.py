"""Oxygen and collection-window stratification for the Liu figure."""

import json
from pathlib import Path
import sys

from .exchange import LOCK
from .measures import DATA, OUT, digest, native, read, write, write_json

DEST = OUT / "exchange"
KEY = {"3A": "glucose", "3B": "lactate", "3D": "glutamine"}


def observations():
    return {
        (int(r["condition"].split("%")[0]), KEY[r["panel"]]): r
        for r in read(DATA / "exchange" / "liu_fig3_hela.csv")
    }


def compare(rows):
    data = observations()
    points = []
    scores = []
    for z in rows:
        o = int(z["oxygen_percent"])
        group = dict(
            scenario=z["scenario"],
            oxygen_percent=o,
            start_h=z["start_h"],
            end_h=z["end_h"],
            basis=z["basis"],
        )
        yy, pp = [], []
        for key in KEY.values():
            obs = data[o, key]
            y, p = float(obs["mean"]), float(z[key])
            points.append(
                dict(
                    **group,
                    name=key,
                    observed=y,
                    sd=obs["sd"],
                    read=obs["reading_error"],
                    predicted=p,
                    error=p - y,
                    absolute=abs(p - y),
                    fold=p / y,
                    role="input" if key == "glutamine" else "transfer",
                )
            )
            if key != "glutamine":
                yy.append(y)
                pp.append(p)
        scores.append(
            dict(
                **group,
                **native(pp, yy),
                observed_yield=yy[1] / yy[0],
                predicted_yield=pp[1] / pp[0],
            )
        )
    active = {
        (r["scenario"], r["oxygen_percent"], r["name"]): r
        for r in points
        if r["basis"] == "mean" and float(r["start_h"]) == 48.0 and float(r["end_h"]) == 72.0
    }
    ratios = []
    for tag in dict.fromkeys(r["scenario"] for r in points):
        for key in KEY.values():
            a, b = active[tag, 1, key], active[tag, 21, key]
            y = a["observed"] / b["observed"]
            p = a["predicted"] / b["predicted"]
            ratios.append(
                dict(
                    scenario=tag,
                    name=key,
                    observed=y,
                    predicted=p,
                    error=p - y,
                    absolute=abs(p - y),
                    no_change=abs(1 - y),
                )
            )
    return points, scores, ratios


def save(rows, dest):
    records = compare(rows)
    for key, arr in zip(("levels", "scores", "ratios"), records, strict=True):
        write(dest / (key + ".csv"), arr)
    return records


def release(dest=DEST):
    cfg = json.loads((LOCK / "settings.json").read_text())
    path = LOCK / "predictions.csv"
    if digest(path) != cfg["prediction_sha256"]:
        raise ValueError("Release requires saved predictions")
    points, scores, ratios = save(read(path), dest)
    write_json(
        dest / "context.json",
        dict(
            source=cfg["source"],
            primary=cfg["primary"],
            baseline=cfg["baseline"],
            role=cfg["role"],
            units=cfg["units"],
            window=cfg["score"],
            inference="With direct substrate/O2 limitation alone, neither glucose uptake nor lactate "
            "responds strongly to 1% oxygen. This experiment motivates an expression response. "
            "The apparent 1% O2 yield above two can reflect other carbon inputs including pyruvate, "
            "storage, assay scatter or denominator conventions. Preserve the native data.",
            caveats="Liu 3D scale used upstream and shown for context. Its earlier chart resolution "
            "was estimated as ±0.10. Use that wider value if propagating uncertainty. The hypoxia "
            "response is not independent of the underlying levels. Daily observations are alternative "
            "assay mappings, not multiple experiments.",
        ),
    )
    for r in ratios[:3]:
        print(r)


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
