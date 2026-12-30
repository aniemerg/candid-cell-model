"""Fit only after scoring the four untreated HeLa series."""

import json
from math import log

import numpy as np
from scipy.optimize import minimize_scalar

from .density import LOCK, TIMES
from .measures import DATA, OUT, digest, native, read, write, write_json

HERE = OUT / "density"


def assay(file="hela_untreated"):
    rows = read(DATA / f"density/{file}.csv.gz")
    columns = list(dict.fromkeys(r["source_column"] for r in rows))
    pairs = {
        (r["source_column"], float(r["time_h"])): float(r["object_count_percent"]) for r in rows
    }
    raw = np.array([[pairs[j, t] for t in TIMES] for j in columns])
    if raw.min() <= 0 or not np.isfinite(raw).all():
        raise ValueError("Positive object counts required")
    return dict(zip(columns, raw / raw[:, 0, None], strict=True))


def slopes(y):
    t = np.array(TIMES)
    rates = {}
    for start, end in ((0, 24), (0, 48), (0, 72), (24, 48), (48, 72)):
        m = (t >= start) & (t <= end)
        k = np.polyfit(t[m], np.log(y[m]), 1)[0]
        rates[f"k_{start}_{end}"] = k
        rates[f"doubling_{start}_{end}"] = log(2.0) / k if k > 1.0e-9 else None
    return rates


def compare(rows, x):
    rates, summary, pts = [], [], []
    data = np.array(list(x.values()))
    y, sd = data.mean(axis=0), data.std(axis=0, ddof=1)
    for label, z in [*x.items(), ("mean", y)]:
        rates.append(dict(kind="observation", trace=label, endpoint=z[-1], **slopes(z)))
    for name in dict.fromkeys(r["scenario"] for r in rows):
        pred = {float(r["hours"]): float(r["ratio"]) for r in rows if r["scenario"] == name}
        p = np.array([pred[t] for t in TIMES])
        rates.append(dict(kind="prediction", trace=name, endpoint=p[-1], **slopes(p)))
        for t, a, b, c in zip(TIMES, y, sd, p, strict=True):
            pts.append(
                dict(
                    scenario=name, hours=t, observed=a, sd=b, predicted=c, error_log2=np.log2(c / a)
                )
            )
        for label, z in [("mean", y), *x.items()]:
            err = native(np.log2(p[1:]), np.log2(z[1:]))
            summary.append(
                dict(
                    scenario=name,
                    compared=label,
                    **err,
                    endpoint=p[-1],
                    observed=z[-1],
                    endpoint_ratio=p[-1] / z[-1],
                    mae_fold=np.mean(abs(p[1:] - z[1:])),
                )
            )
    return rates, summary, pts


def model(t, parameter, law):
    # Limiting approximations to balanced, instantaneous regulation.
    # Logistic law uses the measured prior growth rate, with one free K/N0.
    if law == "constant":
        return np.exp(t * parameter)
    prior = log(2.0) / 24.67
    return parameter / (1 + (parameter - 1) * np.exp(-prior * t))


def fit(y, stop, law):
    t = np.array(TIMES, dtype=float)
    mask = (t <= stop) & (t > 0)
    bounds = (0.001, 0.06) if law == "constant" else (1.001, 1.0e3)

    def loss(p):
        z = model(t[mask], p, law)
        return np.mean(np.square(np.log2(z / y[mask])))

    opt = minimize_scalar(loss, bounds=bounds, method="bounded", options={"xatol": 1.0e-10})
    z = model(t, opt.x, law)
    mae = np.abs(np.log2(z / y))
    return dict(
        law=law,
        through_h=stop,
        parameter=opt.x,
        training_mae=np.mean(mae[mask]),
        later_mae=np.mean(mae[t > stop]) if stop < 72 else None,
        endpoint=z[-1],
    )


def release(dest=HERE):
    meta = json.loads((LOCK / "settings.json").read_text())
    if digest(LOCK / "predictions.csv") != meta["prediction_sha256"]:
        raise ValueError("Predictions changed")
    x = assay()
    rates, metrics, pts = compare(read(LOCK / "predictions.csv"), x)
    write(dest / "points.csv", pts)
    write(dest / "metrics.csv", metrics)
    write(dest / "growth.csv", rates)
    y = np.mean(list(x.values()), axis=0)
    fits = [
        dict(column=label, **fit(z, stop, law))
        for label, z in [("mean", y), *x.items()]
        for stop in (24, 36, 48, 72)
        for law in ("constant", "logistic")
    ]
    write(dest / "development.csv", fits)
    write_json(
        dest / "context.json",
        dict(
            source=meta["source"],
            role="Untreated 6b initially reserved, now development.",
            correction="The pre-release metadata called these FUCCI cells. Fig 6b is untreated HeLa, not the Fig 9 reporter experiment. The measured observable is object count percent.",
            note="Object count percentages divided by own baseline. Four columns, statistical "
            "independence unspecified. Anchor excluded. Rates in h^-1, log2 errors on population ratios. "
            "Constant-growth and logistic approximations are fitted to mean log2 residuals "
            "using prior 24.67 h for the unrestricted logistic doubling. Fitted carrying amount in "
            "multiples of starting apparent abundance. It is not cells per cm². Fits through each "
            "cutoff are retrospective temporal splits, with no 6c data.",
        ),
    )
    for r in metrics:
        if r["compared"] == "mean":
            print(r["scenario"], round(r["mae"], 4), round(r["endpoint"], 3))
    print(
        "development",
        [
            (
                r["through_h"],
                r["law"],
                round(r["parameter"], 4),
                round(r["later_mae"], 4) if r["later_mae"] is not None else None,
            )
            for r in fits[:8]
        ],
    )


if __name__ == "__main__":
    release()
