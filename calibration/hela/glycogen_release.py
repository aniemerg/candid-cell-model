"""Score the overnight HeLa glycogen assay as a normalized dose response."""

import json

import numpy as np

from .glycogen import LOCK, NUMBERS, DOSES
from .measures import DATA, OUT, digest, native, read, write, write_json


def scores(name, seed, x, y, hours, counts):
    raw = x / x[-1]
    ref = y / y[-1]
    blank = (x - x[0]) / (x[-1] - x[0])
    contrast = (y - y[0]) / (y[-1] - y[0])
    s = native(raw[:-1], ref[:-1])
    normalized = native(blank[1:-1], contrast[1:-1])
    return dict(
        model=name,
        initial_cells=seed,
        time_h=hours,
        number_scaling=counts,
        **s,
        contrast_mae=normalized["mae"],
        contrast_n=normalized["n"],
        five_mM_bias=raw[1] - ref[1],
    )


def release(output=OUT):
    cfg = json.loads((LOCK / "settings.json").read_text())
    if cfg["prediction_sha256"] != digest(LOCK / "prediction.csv"):
        raise ValueError("Changed forecast")
    measurements = read(DATA / "glycogen/leippe_fig_s2.csv")
    estimates = read(LOCK / "prediction.csv")
    d = np.array(DOSES)
    scores_by_count, details = [], []
    endpoints = []
    for seed in NUMBERS:
        values = {
            float(r["glucose_added_mM"]): r
            for r in measurements
            if int(r["cells_per_well"]) == seed
        }
        y = np.array([float(values[v]["mean_RLU_approx"]) for v in DOSES])
        for name, x in {
            "linear": d,
            "plateau": (d > 0.0).astype(float),
            "michaelis": d / (d + 5.0),
        }.items():
            scores_by_count.append(scores(name, seed, x, y, None, "shape"))
        candidates = {}
        for row in estimates:
            if int(row["initial_cells"]) != seed:
                continue
            key = (row["scenario"], float(row["time_h"]), row["number_scaling"])
            candidates.setdefault(key, {})[float(row["glucose_added_mM"])] = row
        for (name, h, n_model), trial in candidates.items():
            x = np.array([float(trial[v]["glycogen_well_pg"]) for v in DOSES])
            score = scores(name, seed, x, y, h, n_model)
            scores_by_count.append(score)
            if h == cfg["hours"] and n_model == cfg["number_scaling"]:
                for i, v in enumerate(DOSES):
                    details.append(
                        dict(
                            model=name,
                            cells=seed,
                            dose_mM=v,
                            used_as_denominator=int(v == 20.0),
                            target_rlu=y[i],
                            sd_rlu=float(values[v]["SD_RLU_approx"]),
                            relative_observed=y[i] / y[-1],
                            relative_predicted=x[i] / x[-1],
                            converted_prediction_rlu=x[i] / x[-1] * y[-1],
                            predicted_pg=trial[v]["glycogen_pg"],
                            medium_at_harvest_mM=trial[v]["remaining_glucose_mM"],
                        )
                    )
            if name == cfg["primary"] and h == cfg["hours"] and n_model == cfg["number_scaling"]:
                endpoints.append((x, y))
    summary = []
    for name, h, mode in dict.fromkeys(
        (r["model"], r["time_h"], r["number_scaling"]) for r in scores_by_count
    ):
        matched = [
            r
            for r in scores_by_count
            if (r["model"], r["time_h"], r["number_scaling"]) == (name, h, mode)
        ]
        summary.append(
            dict(
                model=name,
                time_h=h,
                number_scaling=mode,
                post_normalization_n=sum(r["n"] for r in matched),
                nominal=int(
                    name == cfg["primary"] and h == cfg["hours"] and mode == cfg["number_scaling"]
                ),
                **{
                    k: np.mean([r[k] for r in matched])
                    for k in ("mae", "bias", "contrast_mae", "five_mM_bias")
                },
            )
        )
    (a, b), (u, v) = endpoints
    density = [
        dict(
            added_glucose_mM=dose,
            observed_per_seeding_ratio=(v[i] / b[i]) * 0.8,
            model_per_seeding_ratio=(u[i] / a[i]) * 0.8,
        )
        for i, dose in enumerate(DOSES)
    ]
    folder = output / "glycogen"
    for label, rows in (
        ("observed", details),
        ("scores", scores_by_count),
        ("summary", summary),
        ("density", density),
    ):
        write(folder / (label + ".csv"), rows)
    write_json(
        folder / "readout.json",
        dict(
            shape="Normalize plated counts separately to their own positive 20 mM response. "
            "The blank-adjusted contrast also spends the no-added-glucose value. "
            "No calibration of the RLU to absolute glycogen mass.",
            density="50k/40k RLU per seeded cell. An endpoint ratio also depends on growth, "
            "attachment and assay saturation. Do not interpret as glycogen measured per viable cell.",
            uncertainty="SD over four wells, approximate digitization ±5000 RLU/pixel. "
            "Numbers of independent cultures and the blank covariance are unknown.",
            release=digest(DATA / "glycogen/leippe_fig_s2.csv"),
        ),
    )
    for row in summary:
        if row["number_scaling"] == "shape" or (
            row["time_h"] == 16 and row["number_scaling"] == "growing"
        ):
            print(row["model"], round(row["mae"], 4), round(row["contrast_mae"], 4))


if __name__ == "__main__":
    release()
