"""Evaluate the prespecified HeLa energy and growth transfer by assay."""

import json
from pathlib import Path
import sys

import numpy as np

from .hant import LOCK, BATHS, MINUTES
from .measures import DATA, OUT, digest, native, read, write, write_json

DEST = OUT / "hant"
TREAT = ("DMSO", "oligomycin 1 uM", "oligomycin 2.5 uM")


def released():
    obs = read(DATA / "hant/fig3.csv")
    a, b, d = ({} for _ in range(3))
    for r in obs:
        y = float(r["mean"])
        if r["panel"] == "3d":
            d[r["condition"], r["treatment"]] = y
        else:
            (a if r["panel"] == "3a" else b)[r["condition"], int(r["end_h"])] = y
    return a, b, d


def campaign():
    cfg = json.loads((LOCK / "settings.json").read_text())
    for s in ("culture", "ATP"):
        if digest(LOCK / (s + ".csv")) != cfg[s + "_sha256"]:
            raise ValueError("Changed forecast")
    return read(LOCK / "culture.csv"), read(LOCK / "ATP.csv")


def summarize(records):
    result = []
    for key in dict.fromkeys(
        (x["scenario"], x["panel"], x["adaptation_h"], x["exposure_min"], x["activity"])
        for x in records
    ):
        group = [
            r
            for r in records
            if (r["scenario"], r["panel"], r["adaptation_h"], r["exposure_min"], r["activity"])
            == key
        ]
        evaluable = [r for r in group if r["use"]]
        if not evaluable:
            continue
        x = np.array([r["prediction"] for r in evaluable])
        y = np.array([r["observation"] for r in evaluable])
        result.append(
            dict(
                zip(
                    ("scenario", "panel", "adaptation_h", "exposure_min", "activity"),
                    key,
                    strict=True,
                ),
                **native(x, y),
                flat_mae=float(np.mean(abs(1.0 - y))),
                display_mae=np.mean(
                    [abs(r["prediction"] - r["observation"]) for r in group if not r["anchor"]]
                ),
            )
        )
    return result


def release(dest=DEST):
    raw, atp = campaign()
    a, b, d = released()
    records = []

    def pair(name, label, med, end, drug, p, y, anchor=False, omitted=False, time=None, left=None):
        records.append(
            dict(
                scenario=name,
                panel=label,
                medium=med,
                culture_h=end,
                drug=drug,
                adaptation_h=end if time is not None else None,
                exposure_min=time,
                activity=left,
                prediction=p,
                observation=y,
                difference=p - y,
                anchor=int(anchor),
                use=int(not (anchor or omitted)),
            )
        )

    for name in dict.fromkeys(r["scenario"] for r in raw):
        rates = {(r["medium"], int(r["end_h"])): r for r in raw if r["scenario"] == name}
        for (med, t), v in rates.items():
            pair(name, "3a", med, t, "none", float(v["biomass_fold"]), a[med, t] / a[med, 0])
            x = float(v["lactate_mM_per_mg"]) / float(rates["CTRL", 24]["lactate_mM_per_mg"])
            pair(
                name,
                "3b",
                med,
                t,
                "none",
                x,
                b[med, t] / b["CTRL", 24],
                med == "CTRL" and t == 24,
                med == "GLN" and t == 48,
            )
        x = {
            (
                r["medium"],
                int(r["adaptation_h"]),
                float(r["remaining"]),
                float(r["drug_min"]),
            ): float(r["ATP_nmol_mg"])
            for r in atp
            if r["scenario"] == name
        }
        for end in (24, 48):
            for t in (0.0,):
                # DMSO-equivalent before exposure on common support
                ratio = x["GLN", end, 1.0, t] / x["CTRL", end, 1.0, t]
                pair(
                    name,
                    "3d_medium",
                    "GLN",
                    end,
                    "none",
                    ratio,
                    d["GLN", "DMSO"] / d["CTRL", "DMSO"],
                    time=t,
                    left=1.0,
                )
            if name == "original":
                continue
            for t in MINUTES:
                for residual in (0.0, 0.1, 0.5) if name == "responsive" else (0.0,):
                    for med in BATHS:
                        for drug in TREAT:
                            v = 1.0 if drug == "DMSO" else residual
                            for label, ref in (("3d", "CTRL"), ("3d_within", med)):
                                pair(
                                    name,
                                    label,
                                    med,
                                    end,
                                    drug,
                                    x[med, end, v, t] / x[ref, end, 1.0, t],
                                    d[med, drug] / d[ref, "DMSO"],
                                    med == ref and drug == "DMSO",
                                    time=t,
                                    left=residual,
                                )
    metrics = summarize(records)
    write(dest / "metrics.csv", metrics)
    write(dest / "points.csv.gz", records)
    select = [
        r
        for r in records
        if r["scenario"] == "responsive"
        and r["panel"] in ("3a", "3b", "3d")
        and (
            r["exposure_min"] is None
            or (r["adaptation_h"], r["exposure_min"], r["activity"]) == (24, 30.0, 0.0)
        )
    ]
    write(dest / "primary.csv", select)
    write_json(
        dest / "context.json",
        dict(
            source="https://doi.org/10.1098/rsob.150108",
            role="Partly exposed, numerical forecast saved before vector extraction.",
            caveats="3a count × modeled protein per cell divided by initial biomass vs relative "
            "SRB signal. 3b fold reference assumed CTRL 0–24 h. No visible GLN 24–48 h bar "
            "is unresolved and omitted in MAE. Display MAE treats it as a plotted zero. "
            "3d axis µM/µg, without extract volume a mass-specific concentration cannot be "
            "converted to amount per cell. Normalize to CTRL DMSO and separately to matched DMSO. "
            "Repeated doses have the same modeled effect. Activity sensitivity is not a drug fit. "
            "No replicated-mean inference based on digitization precision.",
        ),
    )
    for r in select:
        print(
            r["panel"],
            r["medium"],
            r["culture_h"],
            r["drug"],
            round(r["prediction"], 3),
            round(r["observation"], 3),
            r["use"],
        )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
