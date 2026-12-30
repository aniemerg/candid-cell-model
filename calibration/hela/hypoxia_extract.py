"""Extract HeLa RNA changes for the explicit metabolic and q-system genes.

GSE186370 featureCounts. Choose sample labels, not GEO matrix order.
Process development (24 h) and withheld (1 h) separately.
"""

import csv
import gzip
from pathlib import Path
import sys

import numpy as np
from runs.hela import metabolism, fuel
from .measures import DATA, FROZEN, digest, read, write, write_json

DEST = DATA / "hypoxia"
GENES = metabolism.GENES + fuel.NEW
SOURCE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186370/suppl/GSE186370_featurecounts.txt.gz"
SHA = "6bb3be95aad1d24ad73af8df436986dcfff6381b536a211a3f1a218f88117041"


def extract(file, hours=24, dest=DEST):
    if hours not in (1, 24) or digest(file) != SHA:
        raise ValueError("Use the specified GEO file and time point")
    ids = {
        r["gene_symbol"]: r["ensembl_gene_id"]
        for r in read(FROZEN / "absolute_translation" / "forecast.csv.gz")
    }
    samples = [f"HeLa_{t}H_n{i}" for t in (0, hours) for i in (1, 2, 3)]
    names = []
    counts = []
    with gzip.open(file, "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            names.append(r["ensembl_gene_id"])
            counts.append([int(r[s]) for s in samples])
    mx = np.array(counts)
    valid = mx.min(axis=1) > 0
    scale = np.median(mx[valid] / np.exp(np.log(mx[valid]).mean(axis=1, keepdims=True)), axis=0)
    norm = mx / scale
    out = []
    idx = {v: i for i, v in enumerate(names)}
    missing = []
    for name in GENES:
        key = ids.get(name)
        if not key or key not in idx:
            missing.append(name)
            continue
        i = idx[key]
        a, b = norm[i, :3], norm[i, 3:]
        eligible = bool(min(a.mean(), b.mean()) >= 10)
        ratio = b.mean() / a.mean() if a.mean() > 0 else None
        omit = [
            np.delete(b, j).sum() / np.delete(a, k).sum()
            for j in range(3)
            for k in range(3)
            if np.delete(a, k).sum() > 0
        ]
        out.append(
            dict(
                gene=name,
                ensembl=key,
                **dict(zip(samples, mx[i])),
                norm_control=a.mean(),
                norm_hypoxia=b.mean(),
                fold=ratio,
                minimum=min(omit) if omit else None,
                maximum=max(omit) if omit else None,
                eligible=int(eligible),
            )
        )
    write(dest / f"rna_{hours}h.csv", out)
    write_json(
        dest / f"normalization_{hours}h.json",
        dict(
            source=SOURCE,
            sha256=SHA,
            time_h=hours,
            context="Control siRNA, 21% O2 to 1% O2. DMEM, 10% FBS, 2 mM glutamine. "
            "Only the six named HeLa libraries enter these size factors.",
            rows=len(names),
            nonzero=int(valid.sum()),
            median_ratios=dict(zip(samples, scale)),
            reference="All six positive counts required to set the median-ratio scale. "
            "Use ratio of group means of size-factor normalized counts. No length "
            "normalization across genes, no use of A549. The count ratio is a proxy "
            "for relative RNA, not a measured transcription rate or copies/cell.",
            minimum_counts="Require each group mean >=10 normalized counts. Leave one "
            "library out of each arm independently for extrema with fixed size factors.",
            requested=list(GENES),
            missing=missing,
        ),
    )
    print(missing, len(out), len(names), valid.sum())
    for r in out:
        print(r["gene"], round(r["fold"], 3) if r["fold"] else "-", r["eligible"])


if __name__ == "__main__":
    extract(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 24)
