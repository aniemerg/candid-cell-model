"""Score the HeLa lanes of Tuorto Fig 1C with uncertainty in duration and densitometry."""

import json
from collections import defaultdict

import numpy as np

from .measures import DATA, OUT, digest, native, read, write, write_json
from .q_transfer import DOSES, LOCK


def release(output=OUT):
    folder = output / "q_transfer"
    src = DATA / "q_transfer"
    cfg = json.loads((LOCK / "settings.json").read_text())
    if cfg["prediction_sha256"] != digest(LOCK / "prediction.csv"):
        raise ValueError("Changed forecast")
    y = read(src / "fig1c_hela.csv")
    y = {float(r["q_nM"] or 0.0): float(r["Q_fraction"]) for r in y if r["condition"] != "S"}
    if set(y) != set(DOSES):
        raise ValueError("Dose mismatch")
    d = np.asarray(DOSES)
    z = np.array([y[k] for k in d])
    preds = defaultdict(dict)
    variants = defaultdict(dict)
    for r in read(LOCK / "prediction.csv"):
        k = r["preparation"], r["bath"], float(r["hours"])
        preds[k][float(r["dose_nM"])] = float(r["His_fraction"])
    raw = read(src / "fig1c_sensitivity.csv")
    for r in raw:
        if r["condition"] == "S":
            continue
        k = (r["geometry"], r["method"], r.get("trim", ""), r.get("edge_trim", ""))
        variants[k][float(r["q_nM"] or 0.0)] = float(r["Q_fraction"])
    stack = np.array([[v[k] for k in d] for v in variants.values()])
    if len(raw) != len(stack) * 7:
        raise ValueError("Densitometry variant labels are not unique")
    preds[("threshold", "caption", 0.0)] = dict(zip(d, (d >= 20.0).astype(float)))
    preds[("one_site", "nominal", 0.0)] = dict(zip(d, d / (d + 2.0)))
    rows, matched = [], []
    for (label, bath, t), curve in preds.items():
        p = np.array([curve[k] for k in d])
        a = native(p[1:], z[1:])
        contrast = native((p[1:-1] - p[0]) / (p[-1] - p[0]), (z[1:-1] - z[0]) / (z[-1] - z[0]))
        scores = abs(stack[:, 1:] - p[None, 1:]).mean(axis=1)
        low = native(p[1:3], z[1:3])
        rows.append(
            dict(
                preparation=label,
                bath=bath,
                hours=t,
                **a,
                contrast_mae=contrast["mae"],
                low_dose_mae=low["mae"],
                min_image_mae=scores.min(),
                max_image_mae=scores.max(),
            )
        )
        for j, level in enumerate(d[1:], 1):
            matched.append(
                dict(
                    preparation=label,
                    bath=bath,
                    hours=t,
                    dose_nM=level,
                    predicted=p[j],
                    observed=z[j],
                    error=p[j] - z[j],
                    image_min=stack[:, j].min(),
                    image_max=stack[:, j].max(),
                )
            )
        if (t == 48.0 and bath == "native") or t == 0:
            print(label, round(a["mae"], 5), round(low["mae"], 5), round(scores.max(), 5))
    write(folder / "scores.csv", rows)
    write(folder / "matched.csv", matched)
    write_json(
        folder / "meaning.json",
        dict(
            exposure="Caption revealed 20 nM sufficiency. "
            "No other quantitative heights used before 4d426a780.",
            sensitivity="Maximum and minimum MAE across coherent image extraction variants, "
            "not independent endpoints or statistical intervals. One gel.",
            n_variants=len(stack),
            basis="SF (no serum) conditions the zero and is excluded. "
            "All positive lanes are included once. Contrast uses SF and highest dose for calibration. "
            "The three upper lanes are nearly saturated. The 0.2 and 2 nM pair carries more information.",
            limitations="Model assumes 48 h and 1M starting cells in 2 mL, unspecified in the assay. "
            "See alternative durations and wells. Strong agreement does not identify "
            "an effective uptake rate or guarantee clinical or cellular transfer.",
        ),
    )


if __name__ == "__main__":
    release()
