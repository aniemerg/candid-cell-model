"""Link the saved daily q dosing runs to Hayes Fig 1C, E–J.

Levels have to be interpreted as levels. The cell-count axis has no
documented trypsinization volume and the LDH activity axis would require
an optical path and assay volume. Retain the conditional comparisons.
"""

from collections import defaultdict
import json
from math import log2
from pathlib import Path
import sys

from .measures import DATA, OUT, digest, native, read, write, write_json
from .q_fuel import LOCK

DEST = OUT / "q_fuel"
DATASET = DATA / "q_fuel"
KEY = {
    "E": "LDH_nmol_min_mg",
    "F": "glucose_mM",
    "G": "medium_lactate_mM",
    "H": "glutamine_mM",
    "I": "glutamate_upper_mM",
    "J": "ammonium_upper_mM",
}
LABEL = {"q_minus": 0, "q_plus": 1000}


def observed():
    counts = {(LABEL[r["condition"]], int(r["day"])): r for r in read(DATASET / "fig1c_counts.csv")}
    bars = {(LABEL[r["condition"]], r["panel"]): r for r in read(DATASET / "fig1_bars.csv")}
    return counts, bars


def pairs(path):
    by_case = defaultdict(dict)
    for r in read(path):
        by_case[r["scenario"]][r["protocol"], int(float(r["dose_nM"])), float(r["hours"])] = r
    return by_case


def as_ratio(a, b, resolution):
    # Very small predicted traces in a depleted bath are not meaningful
    # denominators at a graphical read precision of 0.01–0.23 mM.
    return a / b if b > resolution else None


def score_one(tag, p, counts, bars):
    levels, contrasts, summary = [], [], []

    def compare(panel, day, label, unit, protocol, field, measurements, resolution, role):
        pair = [p[protocol, d, 24 * day] for d in (0, 1000)]
        pred = [float(r[field]) for r in pair]
        if panel == "C":
            pred = [x / 1e6 for x in pred]
        y0, y1 = measurements
        a, b = resolution
        ratio = as_ratio(*pred, b if panel != "E" else 0.0)
        observed = y0 / y1
        contrasts.append(
            dict(
                scenario=tag,
                panel=panel,
                protocol=protocol,
                day=day,
                analyte=label,
                observed_ratio=observed,
                read_low=(y0 - a) / (y1 + b),
                read_high=(y0 + a) / (y1 - b),
                predicted_ratio=ratio,
                abs_error=abs(ratio - observed) if ratio is not None else None,
                null_error=abs(1 - observed),
                observed_difference=y0 - y1 if panel != "E" else None,
                predicted_difference=pred[0] - pred[1] if panel != "E" else None,
                status="predicted_denominator_below_reading_resolution" if ratio is None else role,
            )
        )
        for i, d in enumerate((0, 1000)):
            ref = pred_ref = None
            if panel == "C":
                ref = measurements[i] / float(counts[d, 1]["million_cells_per_ml"])
                pred_ref = pred[i] * 1e6 / float(p["count", d, 24]["cells_mL"])
            levels.append(
                dict(
                    scenario=tag,
                    panel=panel,
                    protocol=protocol,
                    day=day,
                    analyte=label,
                    dose_nM=d,
                    observed=measurements[i],
                    read_halfwidth=resolution[i],
                    measured_unit=unit,
                    predicted=pred[i],
                    predicted_unit=unit if panel != "E" else "nmol/min/mg",
                    residual=pred[i] - measurements[i] if panel != "E" else None,
                    observed_over_day1=ref,
                    predicted_over_day1=pred_ref,
                    role=role,
                )
            )

    if ("count", 0, 24) in p:
        for day in range(1, 6):
            obs = [counts[d, day] for d in (0, 1000)]
            compare(
                "C",
                day,
                "count",
                "million cells/mL",
                "count",
                "cells_mL",
                [float(r["million_cells_per_ml"]) for r in obs],
                [float(r["pixel_halfwidth"]) for r in obs],
                "unknown resuspension volume",
            )
    for panel, field in KEY.items():
        for protocol in ("count", "medium") if panel == "E" else ("medium",):
            day = 2 if panel == "E" else 3
            if (protocol, 0, 24 * day) not in p:
                continue
            obs = [bars[d, panel] for d in (0, 1000)]
            role = {
                "E": "LDH ratio only" if protocol == "count" else "LDH density sensitivity",
                "F": "remaining",
                "G": "produced, assumed zero start",
                "H": "remaining",
                "I": "unallocated glutamate as export ceiling",
                "J": "all ammonia released ceiling",
            }[panel]
            if tag == "buffered" and panel in ("F", "G", "H"):
                continue
            compare(
                panel,
                day,
                obs[0]["analyte"],
                obs[0]["unit"],
                protocol,
                field,
                [float(r["mean"]) for r in obs],
                [float(r["pixel_halfwidth"]) for r in obs],
                role,
            )

    def add(group, records, x, y, fun=float):
        if records:
            summary.append(
                dict(
                    scenario=tag,
                    group=group,
                    **native([fun(r[x]) for r in records], [fun(r[y]) for r in records]),
                )
            )

    def subset(key):
        return [r for r in levels if r["panel"] in key]

    add("count_absolute", subset("C"), "predicted", "observed")
    add(
        "count_log2_shape",
        [r for r in subset("C") if r["day"] > 1],
        "predicted_over_day1",
        "observed_over_day1",
        log2,
    )
    add(
        "count_ratio",
        [r for r in contrasts if r["panel"] == "C"],
        "predicted_ratio",
        "observed_ratio",
    )
    for key in "FGHIJ":
        add(KEY[key], subset(key), "predicted", "observed")
    return levels, contrasts, summary


def evaluate(cases, dest):
    counts, bars = observed()
    levels, contrasts, summary = [], [], []
    for tag, p in cases.items():
        a, b, c = score_one(tag, p, counts, bars)
        levels.extend(a)
        contrasts.extend(b)
        summary.extend(c)
    write(dest / "levels.csv", levels)
    write(dest / "contrasts.csv", contrasts)
    write(dest / "scores.csv", summary)
    return contrasts, summary


def release(dest=DEST):
    config = json.loads((LOCK / "settings.json").read_text())
    path = LOCK / "predictions.csv.gz"
    if digest(path) != config["prediction_sha256"]:
        raise ValueError("Forecast differs from the saved release")
    points, summary = evaluate(pairs(path), dest)
    write_json(
        dest / "context.json",
        dict(
            source=config["source"],
            primary=config["primary"],
            condition="Fig 1C under serum-free growth, 1E under lysate assay conditions, "
            "1F–J under separate bicarbonate-free serum-free culture. q minus / q plus.",
            role="First quantitative transfer. Development after the observed mismatch. "
            "First two days overlap in the published count plot. Day 1 conditions the shape. "
            "Absolute counts assume resuspension in a volume equal to the culture volume. "
            "This is unconfirmed. Alternative count ratio cancels a shared multiplier.",
            assay="Positive differences indicate a larger quantity without q. Compare LDH as a ratio only. "
            "Omit ratios whose predicted denominator is smaller than the half-width of a graphical read. "
            "Keep the measured and predicted absolute levels. Blank uncertainty is unknown. The "
            "intervals are coordinate sensitivity, not confidence bounds. Neither glutamate nor "
            "ammonia ceilings are measurements of the fractions excreted.",
            exclusions="Buffered F–H would read the imposed levels. The daily-medium sensitivity only "
            "applies to counts. LDH in the denser setting is a sensitivity on the same point.",
        ),
    )
    for p in points:
        if p["scenario"] == config["primary"]:
            print(
                p["panel"],
                p["protocol"],
                p["day"],
                round(p["observed_ratio"], 4),
                p["predicted_ratio"],
            )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
