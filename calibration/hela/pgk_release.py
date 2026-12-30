"""Jin HeLa PGK1 series and upstream storage, with frozen alternatives."""

import json
from math import log2

import numpy as np

from .pgk import LOCK, FOLDER, NC, KD
from .measures import OUT, digest, read, write, write_json, native

CORE = ("Glc", "G6P_F6P", "FBP", "Pyr", "ATP", "ADP")
EXTRA = ("DHAP", "GA3P", "3PG", "2PG", "PEP")
UPSTREAM = ("FBP", "DHAP", "GA3P")
ANALYTE = {"glucose_consumption": "glucose", "lactate_generation": "lactate"}
OUTPUT = OUT / "pgk"


def observed():
    pools = {}
    for condition, file in ((NC, "table1_hela_nc"), (KD, "table1_hela_sipgk1")):
        p = {r["analyte"]: float(r["mean"]) for r in read(FOLDER / (file + ".csv"))}
        p["G6P_F6P"] = p["G6P"] + p["F6P"]
        pools[condition] = p
    ratios = {k: pools[KD][k] / pools[NC][k] for k in (*CORE, *EXTRA)}
    curves = {
        (r["condition"], float(r["time_h"]), ANALYTE[r["analyte"]]): float(r["mean"])
        for r in read(FOLDER / "fig8a_hela_time.csv")
    }
    rates = {
        ANALYTE[r["analyte"]]: float(r["relative_rate"])
        for r in read(FOLDER / "fig8a_hela_rates.csv")
        if r["condition"] == KD and r["analyte"] in ANALYTE
    }
    return pools, ratios, curves, rates


def rate(rows, k, norm=""):
    """Least-squares slope with a free intercept over six nonzero times."""
    t = np.asarray(sorted(x for x in rows if 1 <= x <= 6 and x == int(x)))
    return np.polyfit(t, [float(rows[x][k + norm]) for x in t], 1)[0]


def compare(dataset, assays=None):
    if assays is None:
        assays = observed()
    pools, ratios, curves, rates = assays
    summary, pts = [], []
    for name, dose in dict.fromkeys((r["scenario"], float(r["glucose_mM"])) for r in dataset):
        pred = {
            cond: {
                float(r["hours"]): r
                for r in dataset
                if r["scenario"] == name
                and float(r["glucose_mM"]) == dose
                and r["condition"] == cond
            }
            for cond in (NC, KD)
        }
        for k in ANALYTE.values():
            for cond, table in pred.items():
                for t in range(1, 7):
                    for norm in ("", "_start", "_end"):
                        y = curves[cond, t, k]
                        x = float(table[t][k + norm])
                        pts.append(
                            dict(
                                scenario=name,
                                glucose_mM=dose,
                                measurement="trajectory" + norm,
                                condition=cond,
                                hours=t,
                                analyte=k,
                                observed=y,
                                predicted=x,
                                difference=x - y,
                            )
                        )
            x = rate(pred[KD], k) / rate(pred[NC], k)
            y = rates[k]
            pts.append(
                dict(
                    scenario=name,
                    glucose_mM=dose,
                    measurement="activity_ratio",
                    condition="KD/NC",
                    hours=6,
                    analyte=k,
                    observed=y,
                    predicted=x,
                    difference=x - y,
                )
            )
        for key in ratios:
            if not pred[NC][6][key]:
                continue
            y = ratios[key]
            x = float(pred[KD][6][key]) / float(pred[NC][6][key])
            pts.append(
                dict(
                    scenario=name,
                    glucose_mM=dose,
                    measurement="pool_ratio",
                    condition="KD/NC",
                    hours=6,
                    analyte=key,
                    observed=y,
                    predicted=x,
                    difference=x - y,
                )
            )
            for cond in (NC, KD):
                x = float(pred[cond][6][key])
                y = pools[cond][key]
                pts.append(
                    dict(
                        scenario=name,
                        glucose_mM=dose,
                        measurement="pool_mM",
                        condition=cond,
                        hours=6,
                        analyte=key,
                        observed=y,
                        predicted=x,
                        difference=x - y,
                    )
                )
        for metric, kind, keys in (
            ("cumulative", "trajectory", tuple(ANALYTE.values())),
            ("cumulative_start", "trajectory_start", tuple(ANALYTE.values())),
            ("cumulative_end", "trajectory_end", tuple(ANALYTE.values())),
            ("rates", "activity_ratio", tuple(ANALYTE.values())),
            ("pool_ratio_core", "pool_ratio", CORE),
            ("pool_ratio_all", "pool_ratio", CORE + EXTRA),
            ("upstream", "pool_ratio", UPSTREAM),
            ("pool_mM_all", "pool_mM", CORE + EXTRA),
        ):
            match = [
                r
                for r in pts
                if r["scenario"] == name
                and r["glucose_mM"] == dose
                and r["measurement"] == kind
                and r["analyte"] in keys
            ]
            if len(set(r["analyte"] for r in match)) != len(keys):
                continue
            x = np.array([r["predicted"] for r in match])
            y = np.array([r["observed"] for r in match])
            null = kind in ("pool_ratio", "activity_ratio")
            summary.append(
                dict(
                    scenario=name,
                    glucose_mM=dose,
                    metric=metric,
                    **native(x, y),
                    mae_log2=np.mean(abs(np.log2(x / y))) if x.min() > 0 else None,
                    no_response_mae=np.mean(abs(1 - y)) if null else None,
                    no_response_log2=np.mean(abs(np.log2(y))) if null else None,
                )
            )
    return summary, pts


def release(dest=OUTPUT):
    meta = json.loads((LOCK / "settings.json").read_text())
    for file, key in (("predictions", "prediction_sha256"), ("ratios", "ratio_sha256")):
        if digest(LOCK / (file + ".csv")) != meta[key]:
            raise ValueError("Forecast changed")
    summary, pts = compare(read(LOCK / "predictions.csv"))
    write(dest / "metrics.csv", summary)
    write(dest / "points.csv", pts)
    write_json(
        dest / "settings.json",
        dict(
            role="Quantitative partial transfer after NC and lysate data, now development.",
            nominal="8 mM, six hours, cumulative amount per million cells using interval mean count. "
            "Also report start and endpoint count. 6 mM from labeled glucose caption as sensitivity.",
            response="The bars represent relative rates, evaluated by the ratio of free-intercept "
            "linear slopes across the six nonzero graph times in the prediction. "
            "Rates and cumulative measurements are two views of related data. Never pool them.",
            limitations="Two-pixel digitizing uncertainty up to 0.12 µmol/10^6. Table 1 has no "
            "explicit matched assay time. Omit total NAD(H) vs free concentrations and inferred "
            "1,3-BPG. Group G6P and F6P. 3PG/2PG/PEP and GAP/DHAP move in assumed fixed proportions, "
            "so errors over species are descriptive, without an independent-replicates assumption.",
            source=meta["source"],
        ),
    )
    for r in summary:
        if r["glucose_mM"] == 8 and r["metric"] in (
            "cumulative",
            "rates",
            "upstream",
            "pool_ratio_core",
            "pool_ratio_all",
        ):
            print(r["scenario"], r["metric"], round(r["mae"], 4), r["n"])


if __name__ == "__main__":
    release()
