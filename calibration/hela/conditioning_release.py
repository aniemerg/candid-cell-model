"""The metabolic state before transfer and the lactate slope after it."""

from pathlib import Path
import json
import sys

from .conditioning import LOCK, HISTORIES
from .measures import DATA, OUT, digest, read, write, write_json, native

DEST = OUT / "conditioning"
SOURCE = DATA / "fuel"
TITLES = {
    ("lactate", 0.0): "zero",
    ("lactate", 5.0): "five",
    ("glycogen", None): "store",
    ("residual", None): "medium",
}


def observation():
    rows = {}
    for r in read(SOURCE / "conditioning.csv"):
        k = (float(r["initial_mM"]), r["endpoint"], float(r["assay_mM"]) if r["assay_mM"] else None)
        rows[k] = (float(r["mean"]), float(r["sd"]), r["n"])
    for r in read(SOURCE / "glycogen_histories.csv"):
        k = (float(r["initial_glucose_mM"]), "glycogen", None)
        rows[k] = (float(r["glycogen_nmol_glucose_equiv_per_mg_protein"]), float(r["sd"]), r["n"])
    return rows


def evaluate(data):
    obs = observation()
    rows, summary = [], []
    for tag in dict.fromkeys(r["scenario"] for r in data):
        by = {
            (
                float(r["initial_mM"]),
                r["endpoint"],
                float(r["assay_mM"]) if r["assay_mM"] not in ("", None) else None,
            ): float(r["predicted"])
            for r in data
            if r["scenario"] == tag
        }
        for (endpoint, bath), label in TITLES.items():
            z = []
            for g in HISTORIES:
                key = g, endpoint, bath
                y, sd, n = obs[key]
                fit = label == "medium" and g == 25
                p = by[key]
                point = dict(
                    scenario=tag,
                    measure=label,
                    initial_mM=g,
                    observed=y,
                    sd=sd,
                    n_preparations=n,
                    predicted=p,
                    error=p - y,
                    anchor=fit,
                )
                rows.append(point)
                if not fit:
                    z.append(point)
            out = native([v["predicted"] for v in z], [v["observed"] for v in z])
            summary.append(dict(scenario=tag, measure=label, **out))
        low, high = [(g, "lactate", 5.0) for g in (2.5, 25.0)]
        y = obs[low][0] / obs[high][0]
        p = by[low] / by[high]
        rows.append(
            dict(
                scenario=tag,
                measure="memory",
                initial_mM=2.5,
                observed=y,
                sd=None,
                n_preparations=None,
                predicted=p,
                error=p - y,
                anchor=False,
            )
        )
        summary.append(dict(scenario=tag, measure="memory", **native([p], [y])))
    return rows, summary


def score(dest=DEST):
    path = LOCK / "predictions.csv"
    if digest(path) != json.loads((LOCK / "context.json").read_text())["sha256"]:
        raise ValueError("The original conditioning predictions have changed")
    points, stats = evaluate(read(path))
    for r in stats:
        print(r["scenario"], r["measure"], round(r["mae"], 4))
    write(dest / "points.csv", points)
    write(dest / "metrics.csv", stats)
    # Upper bound assuming every measured initial glucosyl residue could
    # yield two lactates between assay readings with no intervening losses.
    y = observation()
    bounds = []
    for g in HISTORIES:
        glyc, sd, _ = y[g, "glycogen", None]
        flux, err, _ = y[g, "lactate", 0.0]
        bounds.append(
            dict(
                initial_mM=g,
                store_nmol_mg=glyc,
                flux_nmol_min_mg=flux,
                lactate_over_10min=10.0 * flux,
                max_from_initial_glycogen=2 * glyc,
                difference=10.0 * flux - 2 * glyc,
                one_sd_low_difference=10.0 * (flux - err) - 2 * (glyc + sd),
                one_sd_high_difference=10.0 * (flux + err) - 2 * (glyc - sd),
            )
        )
    write(dest / "store_limit.csv", bounds)
    write_json(
        dest / "meaning.json",
        dict(
            study="https://doi.org/10.1111/febs.12864",
            comparisons="The three histories arrive at the same 5 mM assay. Lactate formation at 5 and zero, glycogen before preincubation and leftover medium glucose are separate outcomes. "
            "The 2.5/25 ratio recapitulates the 5 mM series and gives no extra independent data. The high-glucose medium residual sets cell density.",
            note="The plus-glucose row is treated as net lactate production in that assay. Acid extraction of the whole suspension motivates LDH extent rather than extracellular export. "
            "No subtraction of the no-glucose arm. A negative simulated value would mean net lactate use.",
            store="Simple bound in nmol/mg protein on mean quantities. At most two lactates per glucosyl residue. "
            "An apparent deficit need not identify any particular alternative source. Different preparations, preincubation and turnover limit the comparison. "
            "The corner shifts of one SD on each mean are descriptive only. They are not a sampling interval or an uncertainty model.",
            status="All retrospective. See the prior-exposure correction in data/fuel.",
        ),
    )


if __name__ == "__main__":
    score(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
