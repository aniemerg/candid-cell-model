"""Bousquet Table S1. Condition on inclusion in the regulated subset."""

from pathlib import Path
import sys
from .hypoxia_release import DATA, DEST, score, predictions, read


def release(dest=DEST):
    z = read(DATA / "hypoxia" / "bousquet_s1.csv")
    rows = predictions("SILAC", 72)
    for tag in ("regulated", "identifier", "conservative"):
        truth = {
            r["gene"]: dict(fold=float(r["normalized_H_L"]))
            for r in z
            if (tag == "regulated" or r["model_accession"] == r["source_accession"])
            and (tag != "conservative" or r["gene"] == r["printed_gene"])
        }
        stats = score(rows, truth, "per_mass", dest, label=tag)
        for r in stats:
            if r["subset"] == "all" and r["scenario"] in ("full", "half", "control", "direct_RNA"):
                print(tag, r["scenario"], r["n"], round(r["mae"], 4), round(r["spearman"], 3))


if __name__ == "__main__":
    release(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
