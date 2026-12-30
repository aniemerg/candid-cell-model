"""Score withheld ratios on identical gene sets. Compare the no-change rule."""

import json
from math import log2
from pathlib import Path
import sys

from runs.hela.hypoxia import GLYCOLYSIS
from .hypoxia_transfer import LOCK, PRIMARY
from .measures import DATA, OUT, digest, native, fold, write, write_json, read

DEST = OUT / "hypoxia"


def predictions(protocol, time):
    info = json.loads((LOCK / "settings.json").read_text())
    p = LOCK / "predictions.csv.gz"
    if (
        digest(p) != info["prediction_sha256"]
        or digest(DATA / "hypoxia" / "rna_24h.csv") != info["inputs_sha256"]
    ):
        raise ValueError("Check prediction and 24 h development files")
    return [r for r in read(p) if r["protocol"] == protocol and float(r["time_h"]) == time]


def score(rows, truth, target, dest=DEST, *, label="rna"):
    data, stats = [], []
    for tag in list(dict.fromkeys(r["scenario"] for r in rows)) + ["no_change", "direct_RNA"]:
        cohort = [
            r
            for r in rows
            if r["scenario"] == (PRIMARY if tag in ("no_change", "direct_RNA") else tag)
        ]
        selected = []
        for r in cohort:
            g = r["gene"]
            if g not in truth:
                continue
            observed = truth[g]
            pred = float({"no_change": 1.0, "direct_RNA": r["input_RNA_24h"]}.get(tag, r[target]))
            y = observed["fold"]
            selected.append(
                dict(
                    scenario=tag,
                    gene=g,
                    panel=int(g in GLYCOLYSIS),
                    observed=y,
                    predicted=pred,
                    log2_error=log2(pred / y),
                    source24h=float(r["input_RNA_24h"]),
                    low=observed.get("minimum"),
                    high=observed.get("maximum"),
                )
            )
        data += selected
        for name, subset in (
            ("all", selected),
            ("glycolysis", [r for r in selected if r["panel"]]),
        ):
            if not subset:
                continue
            p = [r["predicted"] for r in subset]
            y = [r["observed"] for r in subset]
            stat = native([log2(v) for v in p], [log2(v) for v in y])
            stat.update(fold(p, y))
            stats.append(dict(scenario=tag, subset=name, **stat))
    write(dest / (label + "_points.csv"), data)
    write(dest / (label + "_metrics.csv"), stats)
    return stats


def release(dest=DEST):
    held = {
        r["gene"]: {k: float(r[k]) for k in ("fold", "minimum", "maximum")}
        for r in read(DATA / "hypoxia" / "rna_1h.csv")
        if r["eligible"] == "1"
    }
    stats = score(predictions("GEO", 1), held, "mrna_ratio", dest)
    for r in stats:
        if r["subset"] == "all":
            print(r["scenario"], r["n"], round(r["mae"], 5))
    info = json.loads((LOCK / "settings.json").read_text())
    write_json(
        dest / "rna_context.json",
        dict(
            role="Retrospective time transfer in GSE186370 from 24 h to 1 h, same control libraries. "
            "Known time course design. 1 h samples excluded from size factors and model fitting "
            "to the 24 h ratios. Mean absolute log2 residual over the named genes, not biological replicates.",
            primary=PRIMARY,
            source=info["sources"]["rna"],
            caution="RNA is relative and composition-normalized, not absolute molecules per cell. "
            "A step in effective transcription is only one possible interpolation. "
            "No kinetics of oxygen sensing or HIF degradation were inferred.",
        ),
    )


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
