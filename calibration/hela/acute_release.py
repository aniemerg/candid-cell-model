"""Relative and absolute errors for the paired one-hour fuel challenge."""

import json

import numpy as np

from .measures import DATA, OUT, digest, native, read, write, write_json
from .acute_fuel import LOCK

LABELS = {"ATP": "ATP_nmol_mg", "glycogen": "glycogen_ug_1e5"}
DOSES = (5.0, 1.0, 0.25, 0.0)
ORDER = tuple((d, cp) for cp in (0.0, 50.0) for d in DOSES)


def released():
    r = read(DATA / "acute_fuel/summary.csv")
    return {
        label: {
            (float(x["glucose_initial_mM"]), float(x["CP91149_external_uM"])): x
            for x in r
            if x["measurement"] == label
        }
        for label in LABELS
    }


def compare(rows):
    values = released()
    scores, points, deltas = [], [], []
    for label, k in LABELS.items():
        y = np.array([float(values[label][c]["mean"]) for c in ORDER])
        s = np.array([float(values[label][c]["sample_SD"]) for c in ORDER])
        for tag in dict.fromkeys(r["scenario"] for r in rows):
            selected = {
                (float(r["glucose_mM"]), float(r["cp_uM"])): r for r in rows if r["scenario"] == tag
            }
            x = np.array([float(selected[c][k]) for c in ORDER])
            e = x / x[0]
            f = y / y[0]
            a = native(x, y)
            b = native(e[1:], f[1:])
            dc = native(x[4:] - x[:4], y[4:] - y[:4])
            dr = native(e[4:] - e[:4], f[4:] - f[:4])
            scores.append(
                dict(
                    scenario=tag,
                    assay=label,
                    **a,
                    within_one_SD=int((abs(x - y) <= s).sum()),
                    anchor_fold=x[0] / y[0],
                    response_mae=b["mae"],
                    response_rmse=b["rmse"],
                    treatment_mae=dc["mae"],
                    relative_treatment_mae=dr["mae"],
                )
            )
            for i, (d, c) in enumerate(ORDER):
                points.append(
                    dict(
                        scenario=tag,
                        assay=label,
                        glucose_mM=d,
                        cp_uM=c,
                        observed=y[i],
                        sd=s[i],
                        predicted=x[i],
                        difference=x[i] - y[i],
                        observed_relative=f[i],
                        predicted_relative=e[i],
                        anchor=int(i == 0),
                    )
                )
            for i, d in enumerate(DOSES):
                deltas.append(
                    dict(
                        scenario=tag,
                        assay=label,
                        glucose_mM=d,
                        observed=y[i + 4] - y[i],
                        predicted=x[i + 4] - x[i],
                        observed_relative=f[i + 4] - f[i],
                        predicted_relative=e[i + 4] - e[i],
                    )
                )
    return scores, points, deltas


def release(output=OUT):
    cfg = json.loads((LOCK / "settings.json").read_text())
    if cfg["prediction_sha256"] != digest(LOCK / "predictions.csv"):
        raise ValueError("Changed prediction")
    predictions = read(LOCK / "predictions.csv")
    for d, cp in ORDER:
        predictions.append(
            dict(
                scenario="constant",
                glucose_mM=d,
                cp_uM=cp,
                ATP_nmol_mg=2.33 / 0.25,
                glycogen_ug_1e5=1.9,
            )
        )
    scores, points, deltas = compare(predictions)
    folder = output / "acute_fuel"
    for key, rows in (("scores", scores), ("matched", points), ("contrasts", deltas)):
        write(folder / (key + ".csv"), rows)
    # Descriptive unit checks. Do not enforce a closed ATP or carbon
    # balance on endpoints measured in different wells.
    vals = released()
    mass = []
    for d, c in ORDER:
        g = float(vals["glycogen"][d, c]["mean"]) * 10.0
        a = float(vals["ATP"][d, c]["mean"])
        mass.append(
            dict(
                glucose_mM=d,
                cp_uM=c,
                reported_pg_per_cell=g,
                residues_fmol=g / 0.16214,
                free_glucose_basis_fmol=g / 0.18016,
                glycogen_over_250pg_protein=g / 250.0,
                ATP_at_250pg_fmol=a * 0.25,
                ATP_at_250pg_2425um3_mM=a * 0.25 / 2.425,
            )
        )
    write(folder / "units.csv", mass)
    write_json(
        folder / "limitations.json",
        dict(
            status="Published workbook results released after 5048a4bef. "
            "Eight conditions per assay, unpaired means. Compare SD descriptively.",
            units="ATP nmol/mg protein, glycogen micrograms per 100000 cells. "
            "Multiplier 10 to pg/cell confirmed from the printed Fig 2d axis. "
            "No change to reported units. The 250 pg protein normalization, whole-cell "
            "volume and polymer calibration are scenarios only.",
            scoring="Raw scores use eight points. Response uses seven after one control "
            "division. CP minus vehicle at four matched doses uses the same assays. "
            "The relative contrast is in units of vehicle at 5 mM glucose.",
            caveats="The 5 mM value is from different wells than the no-glucose value. "
            "Missing initial glycogen precludes inference of turnover. The nominal "
            "inhibitor dose has no calibrated occupancy in this preparation.",
        ),
    )
    for r in scores:
        print(
            r["assay"],
            r["scenario"],
            *(round(r[k], 4) for k in ("mae", "response_mae", "relative_treatment_mae")),
        )


if __name__ == "__main__":
    release()
