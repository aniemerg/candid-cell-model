"""Estimate preparation effects without the projection's explicitly named proteins.

Morgenstern et al. doi:10.1016/j.cmet.2021.11.001 Table S6. The reported
half time is already corrected for growth in the source. Zecha whole-cell
protein turnover and the mitochondrial fraction need not agree. Do not
reinterpret an Infinite target as an exact rate of zero.
"""

from math import log2
from pathlib import Path
from statistics import median
import sys

from runs.hela.context import ID
from runs.hela.metabolism import EXTENDED
from .measures import OUT, read, write, write_json, digest, native

SOURCE = OUT / "turnover/transfer_proteins.csv.gz"
DEST = OUT / "mito_scale"


def fit(dest=DEST):
    names = {a: g for g, a in {**ID, **dict(EXTENDED)}.items()}
    rec = []
    for r in read(SOURCE):
        if r["study"] != "mito" or r["status"] != "scored":
            continue
        y = float(r["observed_rate_h_inv"])
        x = float(r["shrunk_predicted_h_inv"])
        gene = names.get(r["accession"])
        rec.append(
            dict(
                accession=r["accession"],
                explicit=gene or "",
                source=r["development_status"],
                target_h_inv=y,
                forecast_h_inv=x,
                log_shift=log2(y / x),
                group="named" if gene else "other",
            )
        )
    train = [r for r in rec if not r["explicit"]]
    factor = 2 ** median(r["log_shift"] for r in train)
    common = 2 ** median(log2(r["target_h_inv"]) for r in train)
    strat = {
        z: 2 ** median(r["log_shift"] for r in train if r["source"] == z)
        for z in {r["source"] for r in train}
    }
    scores = []
    for group in ("named", "other"):
        z = [r for r in rec if r["group"] == group]
        y = [log2(r["target_h_inv"]) for r in z]
        for method, values in (
            ("whole", [r["forecast_h_inv"] for r in z]),
            ("shift", [factor * r["forecast_h_inv"] for r in z]),
            ("by_source", [strat.get(r["source"], factor) * r["forecast_h_inv"] for r in z]),
            ("common", [common] * len(z)),
        ):
            m = native([log2(v) for v in values], y)
            scores.append(dict(group=group, method=method, **m))
            print(group, method, len(z), round(m["mae"], 4), flush=True)
    write(dest / "mapping.csv", rec)
    write(dest / "metrics.csv", scores)
    write_json(
        dest / "estimate.json",
        dict(
            source="https://doi.org/10.1016/j.cmet.2021.11.001",
            sha256=digest(SOURCE),
            n_fit=len(train),
            n_explicit=len(rec) - len(train),
            factor=factor,
            common_h_inv=common,
            stratified=strat,
            role="Retrospective after noticing all nine matched named proteins have lower intrinsic losses in the mitochondrial fraction. "
            "Exclude all explicit genes from the shift fit. The median log ratio is the unit-slope least-absolute-error offset. "
            "Within-study preparation transfer only, not an estimate of cell-wide turnover. "
            "Stratified estimates condition on availability of an individual Zecha measurement. "
            "Consider both mixed localization and subtraction of the growth rate when interpreting the shift.",
        ),
    )
    print(factor, common, strat)


if __name__ == "__main__":
    fit(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
