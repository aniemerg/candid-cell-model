"""Matched, dimensionless comparison with ATP/O and whole-well signal."""

from collections import defaultdict
import json
from pathlib import Path
import sys

from .measures import OUT, DATA, digest, read, write, write_json
from .q_coupling import LOCK

DEST = OUT / "q_coupling"


def release(dest=DEST):
    cfg = json.loads((LOCK / "settings.json").read_text())
    path = LOCK / "predictions.csv"
    if digest(path) != cfg["prediction_sha256"]:
        raise ValueError("Forecast has changed")
    data = {(r["panel"], r["condition"]): r for r in read(DATA / "q_respiration" / "fig3_klm.csv")}
    p = defaultdict(dict)
    for r in read(path):
        p[r["scenario"]][int(float(r["dose_nM"]))] = r
    out = []
    for panel, basis in (
        ("K", "substrate_ATP_per_O"),
        ("M", "ATP_well_pmol"),
        ("M", "ATP_fmol"),
        ("M", "ATP_nmol_mg"),
        ("M", "cells"),
    ):
        pair = [data[panel, k] for k in ("q_minus", "q_plus")]
        a, b = [float(r["mean"]) for r in pair]
        w, v = [float(r["pixel_halfwidth"]) for r in pair]
        for tag, z in p.items():
            l, h = [float(z[k][basis]) for k in (0, 1000)]
            out.append(
                dict(
                    scenario=tag,
                    panel=panel,
                    basis=basis,
                    primary=int(panel == "K" or basis == "ATP_well_pmol"),
                    observed_minus=a,
                    observed_plus=b,
                    predicted_minus=l,
                    predicted_plus=h,
                    observed=a / b,
                    low=(a - w) / (b + v),
                    high=(a + w) / (b - v),
                    predicted=l / h,
                    residual=l / h - a / b,
                    mae=abs(l / h - a / b),
                    null_mae=abs(1 - a / b),
                    scale_mae=(abs(l - a) + abs(h - b)) / 2 if panel == "K" else None,
                    required_extra_factor=(a / b) / (l / h),
                )
            )
    write(dest / "contrasts.csv", out)
    write_json(
        dest / "context.json",
        dict(
            source=cfg["source"],
            primary=cfg["primary"],
            baseline=cfg["baseline"],
            role=cfg["role"],
            interpretation="Intact leak fraction is a limited predictor of the permeabilized ATP/O ratio. "
            "The two digitized K bars overlap within reading uncertainty. No evidence of improvement "
            "over a ratio of one. The capacity model misses the direction of the ATP-associated "
            "luminescence change. Do not adopt it as a default. No panel establishes the per-cell "
            "ATP pool or proves ATP synthase reversal. Missing assay conversion and unknown "
            "well counts prevent assigning the residual to an extra hydrolysis reaction.",
            units="K assumes ATP per O atom. Ratio is invariant to the O2 convention. M compares "
            "relative light with pmol/well using linear proportionality and no background. No "
            "raw-unit error between these two quantities. Required_extra_factor is a diagnostic "
            "ratio, never fitted. Read bounds exclude well variation and source error bars.",
            excluded="L plotted nmol O2/mL/min after permeabilization. No model for the "
            "duration or cell concentration of that substrate pulse.",
        ),
    )
    for r in out:
        if r["primary"] and r["scenario"] in ("capacity", "fraction", "reference"):
            print(
                r["scenario"],
                r["panel"],
                *(round(r[k], 5) for k in ("observed", "predicted", "mae")),
            )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
