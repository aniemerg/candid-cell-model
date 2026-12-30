"""Whole-lysate hypoxia protein comparison on the 48 h frozen trajectory."""

from math import exp, log
from pathlib import Path
import sys

from .hypoxia_release import DATA, DEST, score, predictions, read, write_json

PATH = DATA / "hypoxia_protein" / "chachami_lysate.csv"


def observed(how="available"):
    ref = {}
    for r in read(PATH):
        xs = [
            float(r[f"input{i}_normalized_hypoxia_normoxia"])
            for i in (1, 2)
            if r[f"input{i}_normalized_hypoxia_normoxia"]
        ]
        if not xs or (how == "both" and len(xs) < 2):
            continue
        if how in ("1", "2"):
            val = r["input" + how + "_normalized_hypoxia_normoxia"]
            if not val:
                continue
            mean = float(val)
        else:
            mean = exp(sum(map(log, xs)) / len(xs))
        ref[r["gene"]] = dict(
            fold=mean,
            minimum=min(xs) if len(xs) > 1 else None,
            maximum=max(xs) if len(xs) > 1 else None,
        )
    return ref


def release(dest=DEST):
    rows = predictions("SILAC", 48)
    for how in ("available", "both", "1", "2"):
        out = score(rows, observed(how), "per_mass", dest, label="lysate_" + how)
        for r in out:
            if r["subset"] == "all" and r["scenario"] in ("full", "control", "direct_RNA", "half"):
                print(how, r["scenario"], r["n"], round(r["mae"], 3), round(r["spearman"], 3))
    write_json(
        dest / "lysate_context.json",
        dict(
            source="https://doi.org/10.1074/mcp.RA119.001401",
            role="Secondary study found after the 72 h SILAC plan. The existing high-glucose "
            "48 h predictions were frozen before these measurements were obtained. No "
            "parameters or simulated trajectories changed for this comparison. Study "
            "selection and mapping are retrospective. Qualitative directions were exposed.",
            primary="full",
            panel="available",
            basis="Normalized hypoxia/normoxia SILAC before "
            "immunoprecipitation. Use the geometric mean of available positive ratios per "
            "gene. Assess both-available and individual lysates separately. One matched "
            "protein group per gene per input, group can combine isoforms.",
            limits="Nominal oxygen 1% vs control modeled as 19%, unknown pericellular tension "
            "and preparative differences. Equal total lysate mass assumed. No validation "
            "of copies/cell, active complex concentration or turnover flux.",
        ),
    )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
