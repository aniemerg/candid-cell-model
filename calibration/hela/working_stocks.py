"""Restrict expression comparisons to the individually simulated gene products.

The large source-wide tables are calibration evidence. This analysis asks
which differences actually enter the named stocks, after 24 h in a common
buffered context. It does not convert a measured bulk pool into the active,
membrane-bound or assembled fraction of its product.
"""

from dataclasses import replace
import json
from math import log2
from pathlib import Path
import sys
from statistics import mean, median

from runs.hela import fuel
from runs.hela.expression import DELIVERED, MITO_RATE_FACTOR
from runs.hela.cell import Cell, Condition, CellConfig, s
from runs.hela.context import ID
from runs.hela.metabolism import EXTENDED
from .ledger import table
from .measures import OUT, write, write_json, native

DEST = OUT / "working_stocks"
NAMES = {**ID, **dict(EXTENDED)}
STUDIES = ("BJ17", "MO21", "TPM", "spots", "RNA", "sixplex", "mito", "delivered")
OPTIONS = ("whole", "mito", "focused", "global", "combined")
INPUTS = (
    "frozen/abundance/copies.csv.gz",
    "abundance/transfer_proteins.csv.gz",
    "transcripts/transfer_genes.csv.gz",
    "absolute_translation/matched.csv.gz",
    "rna_decay/matched.csv.gz",
    "turnover/transfer_proteins.csv.gz",
    "frozen/transcripts/stocks.csv.gz",
)


def observations():
    copies, ab, tx, fish, dec, turn, mrna = [table(k) for k in INPUTS]
    acc = {a: g for g, a in NAMES.items()}
    raw = {r["accession"]: float(r["raw_median"]) for r in copies}
    d = []

    def put(study, gene, y, b):
        if min(float(y), float(b)) <= 0:
            raise ValueError(f"Nonpositive {study} {gene}")
        d.append(dict(study=study, gene=gene, observed=float(y), reference=float(b)))

    for r in ab:
        a = r["accession"]
        if a in acc and r["status"] == "scored":
            put(r["study"], acc[a], r["observed"], raw[a])
    common = median(float(r["predicted_tpm"]) for r in mrna if float(r["predicted_tpm"]) > 0.0)
    for r in tx:
        if r["gene_symbol"] in NAMES and r["status"] == "matched":
            put("TPM", r["gene_symbol"], r["observed_tpm_mean"], common)
    for r in fish:
        if r["gene_symbol"] in NAMES and r["status"] == "matched_positive":
            y = mean(float(r[f"spots_rep{j}"]) for j in (1, 2))
            put("spots", r["gene_symbol"], y, r["borrowed_330k"])
    for r in dec:
        if r["gene_symbol"] in NAMES:
            put("RNA", r["gene_symbol"], r["target_h_inv"], r["median_h_inv"])
    for r in turn:
        if r["accession"] not in acc or r["status"] != "scored":
            continue
        g = acc[r["accession"]]
        put(r["study"], g, r["observed_rate_h_inv"], r["typical_predicted_h_inv"])
        if r["study"] == "mito" and g in DELIVERED:
            put("delivered", g, r["observed_rate_h_inv"], r["shrunk_predicted_h_inv"])
    if len({(r["study"], r["gene"]) for r in d}) != len(d):
        raise ValueError("Duplicate matches")
    return d


def setup(tag):
    if tag == "shared":
        from runs.hela.shared import configure

        return Cell(configure(CellConfig(well=s.Exposure(base_nm=10.0))))
    if tag not in OPTIONS:
        raise ValueError(tag)
    cfg = fuel.responsive(CellConfig(well=s.Exposure(base_nm=10.0)))
    prior = "focused" if tag == "combined" else tag if tag in ("focused", "global") else "original"
    cfg = replace(
        cfg,
        translation=replace(
            cfg.translation,
            template_prior=prior,
            mitochondrial_turnover=tag in ("mito", "combined"),
        ),
    )
    return Cell(cfg)


def simulate(tag, rtol=2e-7):
    c = setup(tag)
    # Promoted cohorts still draw from the same template and protein
    # totals. The assay always scores exactly its original support.
    extra = c.config.unified.extras() if c.config.unified else ()
    if set(c.program.genes) != set(NAMES).union(g for g, _ in extra):
        raise ValueError("Update explicit assay support")
    rows = c.integrate([0.0, 1.0, 6.0, 12.0, 24.0], Condition(), rtol=rtol).rows()
    r = rows[-1]
    out = []
    for z in observations():
        g = z["gene"]
        j = c.indices[g]
        k = c.program.intrinsic[j]
        p = dict(
            BJ17=r[g + "_chains"],
            MO21=r[g + "_chains"],
            TPM=1e6 * r[g + "_mrna"] / r["mRNA_copies"],
            spots=r[g + "_mrna"],
            RNA=c.program.rna_loss[j] + r["growth_h"],
            sixplex=k + r["growth_h"],
            mito=k,
            delivered=k,
        )[z["study"]]
        out.append(
            dict(
                scenario=tag,
                **z,
                predicted=p,
                error=log2(p / z["observed"]),
                reference_error=log2(z["reference"] / z["observed"]),
            )
        )
    return c, rows, out


def budget(tag, c, r):
    b = c.program
    all_named = [c.indices[g] for g in b.genes if g in DELIVERED]
    return dict(
        scenario=tag,
        time_h=r["time_h"],
        energy_charge=r["energy_charge"],
        growth_h=r["growth_h"],
        mass_pg=r["protein_pg"],
        mRNA=r["mRNA_copies"],
        ribosomes=r["ribosomes"],
        new_aa_s=r["translation_aa_s"],
        translation_atp_eq_s=r["translation_atp_eq_s"],
        free_ribosomes=r["free_ribosomes"],
        ATP_fmol=r["cyt_atp_fmol"] + r["matrix_atp_fmol"],
        assigned_mito_loss_aa_s=sum(
            r[b.genes[j] + "_chains"] * b.intrinsic[j] * b.length[j] for j in all_named
        )
        / 3600.0,
        assigned_mito_synthesis_aa_s=sum(
            r[b.genes[j] + "_chains_h"] * b.length[j] for j in all_named
        )
        / 3600.0,
        energy_error_fmol=r["energy_error_fmol"],
        protein_error_pg=r["protein_error_pg"],
        carbon_error_pmol=r["carbon_error_pmol"],
        nitrogen_error_pmol=r["nitrogen_error_pmol"],
    )


def experiment(dest=DEST):
    m = json.loads((OUT / "mito_scale/estimate.json").read_text())
    if abs(MITO_RATE_FACTOR - m["factor"]) > 1e-10:
        raise ValueError("Rate shift changed")
    pts, stats, budgets = [], [], []
    for name in OPTIONS:
        c, rows, z = simulate(name)
        budgets.extend(budget(name, c, r) for r in rows)
        pts += z
        for study in STUDIES:
            subset = [r for r in z if r["study"] == study]
            for kind in ((name, "predicted"), ("reference", "reference")):
                if kind[0] == "reference" and name != "whole":
                    continue
                s = native(
                    [log2(r[kind[1]]) for r in subset], [log2(r["observed"]) for r in subset]
                )
                stats.append(dict(study=study, scenario=kind[0], **s))
        print(
            name,
            round(budgets[-1]["assigned_mito_loss_aa_s"]),
            round(budgets[-1]["new_aa_s"]),
            flush=True,
        )
    write(dest / "points.csv", pts)
    write(dest / "metrics.csv", stats)
    write(dest / "budgets.csv", budgets)
    write_json(
        dest / "context.json",
        dict(
            role="Conditional comparisons after opening all source tables. Development selection and laboratory conditions differ across studies. "
            "Whole chain abundance and mRNA copy assays refer to named cell stocks, not the bulk complement, an enzyme fraction or a single organelle by default.",
            setup="Buffered 10 mM glucose, 2 mM Gln, initial 10 nM q, reference inoculum. Responsive program after 24 h, "
            "36 explicit gene products. Effective label losses use the simulated growth rate. MitoCoP uses intrinsic rates only.",
            mapping="Require a scored accession or unique gene symbol in the original assay-specific mappings. Missing rates stay missing. "
            "Only seven of the nine matched MitoCoP entries supply named mitochondrial processes. QTRT1/2 remain cytosolic and unchanged. "
            "The separate named-protein comparison of a uniform scale includes them for diagnostic purposes only.",
            membership={
                g: dict(
                    accession=a,
                    mitochondrial=g in DELIVERED,
                    scored=[r["study"] for r in observations() if r["gene"] == g],
                )
                for g, a in NAMES.items()
            },
        ),
    )


if __name__ == "__main__":
    experiment(Path(sys.argv[1]) if len(sys.argv) > 1 else DEST)
