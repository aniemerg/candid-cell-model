"""Estimate effective transcription onset using the 1 h data now in development.

GSE186370 HeLa 21% to 1% oxygen. Leave genes out as a stability
diagnostic only. The independent study is GSE141941.
"""

from math import log2
from pathlib import Path
import sys
from statistics import mean

from runs.hela.cell import Cell
from runs.hela.hypoxia import extent, panel, GLYCOLYSIS
from .hypoxia_transfer import configure
from .measures import DATA, OUT, write, write_json, read

TAUS = (
    0,
    0.05,
    0.10,
    0.15,
    0.2,
    0.25,
    0.30,
    0.35,
    0.40,
    0.45,
    0.50,
    0.6,
    0.7,
    0.8,
    0.9,
    1.0,
    1.25,
    1.5,
    2.0,
    3.0,
    4.0,
    6.0,
    8.0,
    12.0,
)


def fit(dest=OUT / "onset"):
    obs = {r["gene"]: r for r in read(DATA / "hypoxia/rna_1h.csv") if r["eligible"] == "1"}
    c = Cell(configure("GEO", "assay", 1)[0])
    named = {
        g: float(c.program.messages.birth_per_reference_h[c.indices[g]])
        for g in panel()
        if g in obs
    }
    rows = []
    for tau in TAUS:
        for gene, k in named.items():
            target = float(panel()[gene]["fold"])
            factor = max(0.0, 1.0 + (target - 1.0) / extent(k, 24.0, tau))
            ratio = 1.0 + (factor - 1.0) * extent(k, 1.0, tau)
            y = float(obs[gene]["fold"])
            rows.append(
                dict(
                    tau_h=tau,
                    gene=gene,
                    loss_h=k,
                    b=factor,
                    target_24h=target,
                    observed_1h=y,
                    predicted_1h=ratio,
                    error=log2(ratio / y),
                    glycolytic=int(gene in GLYCOLYSIS),
                )
            )
    scores = []
    for tau in TAUS:
        subset = [r for r in rows if r["tau_h"] == tau]
        for name, group in (
            ("all", subset),
            ("glycolysis", [r for r in subset if r["glycolytic"]]),
            ("other", [r for r in subset if not r["glycolytic"]]),
        ):
            scores.append(
                dict(
                    tau_h=tau,
                    subset=name,
                    n=len(group),
                    mae=mean(abs(r["error"]) for r in group),
                    rmse=mean(r["error"] ** 2 for r in group) ** 0.5,
                    clipped=sum(r["b"] == 0 for r in group),
                )
            )
    selected = min((r for r in scores if r["subset"] == "all"), key=lambda r: r["mae"])
    folds = []
    for gene in named:
        oof = min(
            TAUS,
            key=lambda t: mean(
                abs(r["error"]) for r in rows if r["tau_h"] == t and r["gene"] != gene
            ),
        )
        err = {r["tau_h"]: r["error"] for r in rows if r["gene"] == gene}
        folds.append(dict(gene=gene, tau_h=oof, step_error=err[0.0], oof_error=err[oof]))
    write(dest / "development.csv", rows)
    write(dest / "scores.csv", scores)
    write(dest / "omitted_genes.csv", folds)
    stats = dict(
        selected=selected,
        step=scores[0],
        omitted_mae=mean(abs(r["oof_error"]) for r in folds),
        omitted_range_h=[min(r["tau_h"] for r in folds), max(r["tau_h"] for r in folds)],
        source="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186370",
        interpretation="Fit a single effective induction constant by mean absolute log2 error on 1 h transcription with each 24 h anchor fixed. "
        "Analytic inversion uses fixed growth dilution and first-order decay. Check the full dynamics separately. "
        "Small gene omissions share the same RNA samples. This time does not identify gas equilibration, sensing or HIF kinetics separately.",
    )
    write_json(dest / "fit.json", stats)
    print(stats)
    return selected


if __name__ == "__main__":
    fit(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "onset")
