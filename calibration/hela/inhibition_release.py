"""Lactate accumulation is not a direct assay of target engagement."""

import json

import numpy as np

from .inhibition import LOCK
from .measures import DATA, OUT, digest, native, read, write, write_json


def release(output=OUT):
    cfg = json.loads((LOCK / "settings.json").read_text())
    if cfg["prediction_sha256"] != digest(LOCK / "prediction.csv"):
        raise ValueError("Changed forecast")
    all_values = read(DATA / "inhibition/niu_fig2b.csv")
    y = {r["condition"].split("_")[0]: float(r["mean_relative_lactate"]) for r in all_values}
    if y["vehicle"] != 1.0:
        raise ValueError("Unknown normalization")
    estimates = read(LOCK / "prediction.csv")
    levels = sorted(
        (float(r["residual_A"]), float(r["relative_lactate"]))
        for r in estimates
        if r["scenario"] == "nominal" and r["intervention"].startswith("residual_")
    )
    a, b = np.array(levels).T
    if not (np.diff(b) > 0).all():
        raise ValueError("The calculated response cannot be inverted globally")
    pred = {}
    for r in estimates:
        pred.setdefault(r["scenario"], {})[r["intervention"]] = float(r["relative_lactate"])
    pred.update(no_effect={"oxamate": 1.0, "GSK": 1.0}, half_output={"oxamate": 0.5, "GSK": 0.5})
    summary, details, inverse = [], [], []
    compounds = ("oxamate", "GSK")
    observed = [y[c] for c in compounds]
    for scenario, forecast in pred.items():
        values = [forecast[c] for c in compounds]
        summary.append(
            dict(
                scenario=scenario,
                **native(values, observed),
                difference=values[1] - values[0],
                observed_difference=observed[1] - observed[0],
            )
        )
        for label, x in zip(compounds, values, strict=True):
            details.append(
                dict(
                    scenario=scenario,
                    compound=label,
                    predicted=x,
                    observed=y[label],
                    residual=x - y[label],
                )
            )
    for r in all_values:
        label = r["condition"].split("_")[0]
        if label == "vehicle":
            continue
        err = float(r["SD_relative_lactate_approx"])
        for target in (y[label] - err, y[label], y[label] + err):
            if b[0] <= target <= b[-1]:
                k = int(np.searchsorted(b, target))
                inverse.append(
                    dict(
                        compound=label,
                        target=target,
                        lower_grid=a[k - 1],
                        upper_grid=a[k],
                        common_equivalent=np.interp(target, b, a),
                    )
                )
    folder = output / "inhibition"
    write(folder / "scores.csv", summary)
    write(folder / "matched.csv", details)
    write(folder / "output_equivalence.csv", inverse)
    write_json(
        folder / "interpretation.json",
        dict(
            outcome="Two 6 h lactate bar means, normalized to vehicle. n=3. The contrast between "
            "the two treatments was reported as nonsignificant. No forecast credit for vehicle.",
            diagnostic="Interpolate between nominal predictions, setting both site classes to a "
            "common residual fraction. Values at one reported SD either side illustrate "
            "mapping uncertainty. These are model-equivalent outputs, not measurements "
            "of enzyme occupancy or a quantitative treatment calibration.",
            limitations="Acute intracellular drug access and target selectivity, expression changes, "
            "substrate competition, medium volume, cell number and off-target effects "
            "are unresolved. No post-hoc intracellular dose is adopted.",
            source=digest(DATA / "inhibition/niu_fig2b.csv"),
        ),
    )
    print(summary[0], inverse[1], inverse[4])


if __name__ == "__main__":
    release()
