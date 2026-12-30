"""Freeze HeLa transcript forecasts and score a separately supplied ENCODE table.

Development reads Nagaraj and Arango only. ENCODE HeLa-S3 whole-cell poly(A)
ENCSR000CPR remains independent until the forecast is frozen. See
data/mrna/README.md for source context.
"""
import argparse
from collections import Counter, defaultdict
import json
import math
import statistics

from runs.hela.transcripts import (
    ACTIVE_FRACTION, ELONGATION_AA_S, SOURCE_GROWTH_H_INV, TOTAL_MRNA,
    protein_load, template_stock,
)
from runs.hela.turnover import GROWTH_H_INV
from .measures import DATA, FROZEN, OUT, digest, fold, read, write, write_json

DEST = FROZEN / "transcripts"
OUTDIR = OUT / "transcripts"
SOURCE = DATA / "mrna"
PACKING_SPACING_AA = 10.0  # Illustrative ~30-nt ribosome footprint spacing
TARGETS = ("LDHA", "SLC2A1", "QTRT1", "QTRT2", "QNG1", "SLC35F2",
           "QTMAN", "QTGAL", "PFKP", "HK2", "ACTB", "ALDH2")


def unique_groups(rows, key):
    groups = defaultdict(list)
    for row in rows:
        if row[key]:
            groups[row[key]].append(row)
    return groups


def verify_frozen():
    settings = json.loads((DEST / "settings.json").read_text())
    for name, sha in settings["frozen_sha256"].items():
        if digest(DEST / name) != sha:
            raise ValueError("Frozen transcript forecast changed: " + name)
    return settings


def freeze():
    if (DEST / "settings.json").exists():
        return verify_frozen()
    expr_path = SOURCE / "nagaraj_expression.csv.gz"
    decay_path = SOURCE / "arango_wt_half_lives.csv.gz"
    expr, decay = read(expr_path), read(decay_path)
    expr_groups = unique_groups(expr, "gene_symbol")
    decay_groups = unique_groups(decay, "gene_symbol")
    uncapped = [math.log(2) / float(r["wt_half_life_h"]) for r in decay
                if r["gene_symbol"] and len(decay_groups[r["gene_symbol"]]) == 1
                and r["wt_half_life_h"] and float(r["wt_half_life_h"]) > 0
                and r["reported_at_24h_cap"] == "0"]
    fallback = statistics.median(uncapped)
    stocks, excluded = [], []
    for row in expr:
        gene = row["gene_symbol"]
        if not gene or len(expr_groups[gene]) != 1 or float(row["fraction_of_source_fpkm"]) <= 0:
            excluded.append(dict(source_ensembl_ids=row["source_ensembl_ids"],
                                 source_gene_names=row["source_gene_names"],
                                 gene_symbol=gene, reason=row["mapping_status"] if not gene
                                 else "duplicate_or_nonpositive"))
            continue
        d = decay_groups.get(gene, [])
        half = float(d[0]["wt_half_life_h"]) if len(d) == 1 and d[0]["wt_half_life_h"] else None
        if half and half > 0 and math.isfinite(half):
            status = "capped_24h" if d[0]["reported_at_24h_cap"] == "1" else "measured_apparent"
            rate = math.log(2) / half
        else:
            half, rate, status = None, fallback, "median_fallback"
        fraction = float(row["fraction_of_source_fpkm"])
        stocks.append(dict(gene_symbol=gene, source_ensembl_ids=row["source_ensembl_ids"],
                           source_fpkm=float(row["fpkm"]), fraction=fraction,
                           predicted_tpm=fraction * 1e6, half_life_h=half,
                           loss_h_inv=rate, decay_status=status))
    write(DEST / "stocks.csv.gz", stocks)
    write(DEST / "excluded.csv.gz", excluded)
    settings = dict(
        forecast="Unmodified Nagaraj gene FPKM / sum of all source gene FPKM",
        comparison="ENCODE ENCSR000CPR, HeLa-S3 whole-cell poly(A), two biological replicates",
        scoring="Unique gene matches, positive predicted and observed TPM; report zeros and exclusions. "
                "Compare unadjusted TPM and shared-support renormalized TPM, no fitted correction.",
        total_mrna_scenarios=[300000, 580000], active_fraction_scenarios=[.1, .5, 1.0],
        elongation_aa_s=ELONGATION_AA_S, source_growth_h_inv=SOURCE_GROWTH_H_INV,
        decay="BRIC apparent loss minus borrowed source growth, clamped at zero. "
              "Alternative treats BRIC as intrinsic. Capped 24 h is a lower bound on half-life.",
        missing_decay="Median positive uncapped uniquely mapped WT apparent loss",
        median_fallback_h_inv=fallback, stocks=len(stocks), excluded=len(excluded),
        sha256_sources={p.name: digest(p) for p in (expr_path, decay_path)},
        frozen_sha256={name: digest(DEST / name) for name in ("stocks.csv.gz", "excluded.csv.gz")})
    write_json(DEST / "settings.json", settings)
    return settings


def scenarios():
    """Use frozen protein maintenance as input without creating a new synthesis flux."""
    verify_frozen()
    maintenance_path = FROZEN / "turnover/maintenance.csv.gz"
    abundance_path = FROZEN / "abundance/copies.csv.gz"
    proteins = unique_groups(read(maintenance_path), "gene")
    lengths = {r["accession"]: float(r["aa"]) for r in read(abundance_path)}
    rows = []
    for gene in TARGETS:
        ps = proteins.get(gene, [])
        for total in (300000, 580000):
            for active in (.1, .5, 1.0):
                for convention in ("apparent", "intrinsic"):
                    stock = template_stock(gene, total, active, GROWTH_H_INV, convention)
                    if stock is None:
                        rows.append(dict(gene=gene, total_mrna=total, active_fraction=active,
                                         decay_convention=convention, status="unresolved_expression",
                                         total_templates=None, active_templates=None, decay_status=None,
                                         intrinsic_loss_h_inv=None, intrinsic_loss_h=None,
                                         growth_replacement_h=None, transcription_replacement_h=None,
                                         accession=None, protein_synthesis_h=None, aa=None,
                                         chains_per_active_template_s=None, required_ribosomes=None,
                                         ribosomes_per_active_template=None,
                                         packing_fraction=None, minimum_active_fraction=None))
                        continue
                    p = ps[0] if len(ps) == 1 and ps[0]["accession"] in lengths else None
                    synthesis = float(p["synthesis_chains_h"]) if p else None
                    aa = lengths[p["accession"]] if p else None
                    load = protein_load(synthesis, aa, stock["active_templates"]) if p else {}
                    rows.append(dict(gene=gene, total_mrna=total, active_fraction=active,
                                     decay_convention=convention, status="protein_linked" if p else "no_unique_protein",
                                     total_templates=stock["total_templates"], active_templates=stock["active_templates"],
                                     decay_status=stock["source_status"], intrinsic_loss_h_inv=stock["loss_h_inv"],
                                     intrinsic_loss_h=stock["intrinsic_loss_h"],
                                     growth_replacement_h=stock["growth_replacement_h"],
                                     transcription_replacement_h=stock["transcription_replacement_h"],
                                     accession=p["accession"] if p else None, protein_synthesis_h=synthesis, aa=aa,
                                     chains_per_active_template_s=load.get("chains_per_active_template_s"),
                                     required_ribosomes=load.get("required_ribosomes"),
                                     ribosomes_per_active_template=load.get("ribosomes_per_active_template"),
                                     packing_fraction=(load["ribosomes_per_active_template"] / (aa / PACKING_SPACING_AA)
                                         if p and aa > 0 and stock["active_templates"] > 0 else None),
                                     minimum_active_fraction=(load["required_ribosomes"] / (stock["total_templates"] * aa / PACKING_SPACING_AA)
                                         if p and aa > 0 and stock["total_templates"] > 0 else None)))
    write(OUTDIR / "target_scenarios.csv", rows)
    write_json(OUTDIR / "scenario_inputs.json", dict(
        growth_h_inv=GROWTH_H_INV, elongation_aa_s=ELONGATION_AA_S,
        illustrative_ribosome_spacing_aa=PACKING_SPACING_AA,
        sha256_maintenance=digest(maintenance_path), sha256_abundance=digest(abundance_path),
        interpretation="Required mean translating ribosomes = protein chains/s × aa / (aa/s). "
                       "Per-active-template load permits multiple ribosomes. Packing uses an "
                       "illustrative 10 aa spacing and is not an observed occupancy. No protein flux is added."))
    return rows



def release():
    """Compare frozen forecasts with ENCSR000CPR without fitting or filtering by error."""
    import re
    settings = verify_frozen()
    forecasts = read(DEST / "stocks.csv.gz")
    observed_path = SOURCE / "encode_hela_s3_gene_tpm.csv.gz"
    observed_rows = read(observed_path)
    by_id = defaultdict(list)
    for row in observed_rows:
        by_id[re.sub(r"\.\d+$", "", row["gene_id"])].append(row)
    joined = []
    for p in forecasts:
        group = by_id.get(p["source_ensembl_ids"], [])
        y = group[0] if len(group) == 1 else None
        a = float(y["tpm_rep1"]) if y else None
        b = float(y["tpm_rep2"]) if y else None
        status = ("missing_gene" if not group else "ambiguous_id" if len(group) != 1
                  else "zero_in_both" if a == b == 0 else "matched")
        joined.append(dict(gene_symbol=p["gene_symbol"], ensembl_id=p["source_ensembl_ids"],
                           status=status, predicted_tpm=float(p["predicted_tpm"]),
                           observed_tpm_rep1=a, observed_tpm_rep2=b,
                           observed_tpm_mean=(a+b)/2 if y else None))
    matched = [r for r in joined if r["status"] in ("matched", "zero_in_both")]
    p_sum = sum(r["predicted_tpm"] for r in matched)
    y_sum = sum(r["observed_tpm_mean"] for r in matched)
    scores = []
    for cohort in ("all", "targets"):
        common = [r for r in matched if cohort == "all" or r["gene_symbol"] in TARGETS]
        positive = [r for r in common if r["observed_tpm_mean"] > 0]
        for endpoint in ("raw_tpm", "shared_support_tpm"):
            if not positive:
                continue
            p = [r["predicted_tpm"] for r in positive]
            y = [r["observed_tpm_mean"] for r in positive]
            if endpoint == "shared_support_tpm":
                p = [v / p_sum * 1e6 for v in p]
                y = [v / y_sum * 1e6 for v in y]
            scores.append(dict(cohort=cohort, endpoint=endpoint, **fold(p, y)))
    replicates = [r for r in matched if r["observed_tpm_rep1"] > 0 and r["observed_tpm_rep2"] > 0]
    diagnostics = dict(status_counts=dict(Counter(r["status"] for r in joined)),
                       source_forecasts=len(forecasts), encode_gene_rows=len(observed_rows),
                       shared_predicted_tpm_sum=p_sum, shared_observed_tpm_sum=y_sum,
                       replicate_agreement_positive=fold(
                           [r["observed_tpm_rep1"] for r in replicates],
                           [r["observed_tpm_rep2"] for r in replicates]) if replicates else None,
                       sha256_observations=digest(observed_path),
                       sha256_frozen_stocks=settings["frozen_sha256"]["stocks.csv.gz"],
                       note="TPM from independent HeLa-S3, mean of biological replicates. "
                            "Zeros and missing IDs are counted separately. Shared-support "
                            "normalization uses all matched genes including observed zeros. "
                            "No parameter is fitted to the held-out data.")
    write(OUTDIR / "transfer_genes.csv.gz", joined)
    write(OUTDIR / "transfer_scores.csv", scores)
    write_json(OUTDIR / "transfer_diagnostics.json", diagnostics)
    for row in scores:
        print(row["cohort"], row["endpoint"], row["n"], f'{row["median_fold"]:.2f}x')
    return scores


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("development", "release"))
    args = parser.parse_args()
    if args.phase == "development":
        s = freeze()
        scenarios()
        print("Frozen", s["stocks"], "gene forecasts")
    else:
        release()
