"""PGK activity contrasts at different medium and density conditions."""

import json
from pathlib import Path
import sys

import numpy as np

from .pgk import KD
from .pgk_transfer import LOCK
from .measures import DATA, OUT, digest, read, write, write_json, native

SOURCE = DATA / "pgk_transfer"
DEST = OUT / "pgk_transfer"


def summarize(records, scenario, metric, panel):
    y = np.array([x["observed"] for x in records])
    p = np.array([x["predicted"] for x in records])
    err = np.array([x["reading"] for x in records])
    return dict(
        scenario=scenario,
        metric=metric,
        panel=panel,
        **native(p, y),
        within_reading=np.mean(abs(p - y) <= err),
        mae_above_reading=np.maximum(abs(p - y) - err, 0).mean(),
        no_response_mae=np.mean(abs(1.0 - y)) if metric == "rate_ratio" else None,
    )


def release(dest=DEST):
    meta = json.loads((LOCK / "settings.json").read_text())
    if (
        digest(LOCK / "slopes.csv") != meta["slopes_sha256"]
        or digest(LOCK / "predictions.csv.gz") != meta["predictions_sha256"]
    ):
        raise ValueError("Frozen PGK transfer changed")
    slopes = read(LOCK / "slopes.csv")
    curves = read(LOCK / "predictions.csv.gz")
    obs = [r for r in read(SOURCE / "relative_rates.csv") if r["condition"] == KD]
    absobs = read(SOURCE / "fig11_selected_points.csv")
    summary, points = [], []
    for tag in ["primary", *dict.fromkeys(r["scenario"] for r in slopes)]:
        for panel in ("11", "12", "13"):
            name = tag if tag != "primary" else ("joint" if panel == "12" else "revised")
            for r in obs:
                if not r["figure"].startswith(panel):
                    continue
                a = r["analyte"].split("_")[0]
                level = float(r["level"])
                y = float(r["relative_rate"])
                pred = [
                    u
                    for u in slopes
                    if u["panel"] == panel
                    and float(u["level"]) == level
                    and u["scenario"] == name
                    and u["analyte"] == a
                    and int(u["end_h"]) == 6
                ]
                values = {t["normalization"]: float(t["ratio"]) for t in pred}
                points.append(
                    dict(
                        scenario=tag,
                        variant=name,
                        metric="rate_ratio",
                        panel=panel,
                        analyte=a,
                        level=level,
                        condition="KD/NC",
                        hours=6,
                        observed=y,
                        reading=float(r["pixel_halfwidth"]),
                        predicted=values["mean"],
                        start=values["start"],
                        end=values["end"],
                        difference=values["mean"] - y,
                    )
                )
        for r in absobs:
            name = tag if tag != "primary" else "revised"
            a = r["analyte"].split("_")[0]
            t = int(r["time_h"])
            y = float(r["cumulative"])
            (x,) = [
                x
                for x in curves
                if x["scenario"] == name
                and x["panel"] == "11"
                and float(x["level"]) == 8.0
                and x["condition"] == r["condition"]
                and float(x["time_h"]) == t
            ]
            points.append(
                dict(
                    scenario=tag,
                    variant=name,
                    metric="umol_million",
                    panel="11",
                    analyte=a,
                    level=8.0,
                    condition=r["condition"],
                    hours=t,
                    observed=y,
                    reading=float(r["pixel_halfwidth"]),
                    predicted=float(x[a]),
                    start=float(x[a + "_start"]),
                    end=float(x[a + "_end"]),
                    difference=float(x[a]) - y,
                )
            )
        for k, panels in (("rate_ratio", ("11", "12", "13", "all")), ("umol_million", ("11",))):
            for panel in panels:
                z = [
                    x
                    for x in points
                    if x["scenario"] == tag
                    and x["metric"] == k
                    and (x["panel"] == panel or panel == "all")
                ]
                summary.append(summarize(z, tag, k, panel))
    write(dest / "metrics.csv", summary)
    write(dest / "points.csv", points)
    write_json(
        dest / "settings.json",
        dict(
            source=meta["source"],
            primary=meta["primary"],
            partial="Relative effects in the same HeLa study. Qualitative conclusion known. "
            "22 bar pairs across 11 media or densities. Cumulative absolute scores restricted to 12 "
            "separable markers in the 8 mM panel. Bar resolutions are approximate, not biological SD.",
            note="No scale inferred from the held bars. Fig 12 time courses have protein normalization "
            "and are not scored. Fig 12C rate ratios may retain differences in protein per cell. "
            "Under the reference conditions biomass is effectively constant per cell, while stress "
            "can change it. No comparable within-study seeding exposures for Vmax fitting.",
        ),
    )
    for r in summary:
        if r["panel"] == "all" or r["metric"] == "umol_million":
            print(r["scenario"], r["metric"], round(r["mae"], 5), r["n"], r["no_response_mae"])


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
