"""Calibrate ribosome residence allocation using Arango WT footprints.

The independent Park HeLa asynchronous study remains sealed until release.
Protein synthesis flux is fixed by the turnover model. Allocation changes
ribosome residence time, not synthesis or its energetic cost.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math

import numpy as np
from scipy.optimize import least_squares

from runs.hela.allocation import (
    MAX_AA_S, MIN_AA_S, REFERENCE_AA_S, SPACING_AA, allocate_with_prior,
)
from runs.hela.transcripts import ACTIVE_FRACTION
from .measures import DATA, FROZEN, OUT, digest, fold, read, write, write_json

DEST = FROZEN / "allocation"
OUTDIR = OUT / "allocation"
SOURCE = DATA / "allocation"
TARGETS = ("LDHA", "SLC2A1", "QTRT1", "QTRT2", "QNG1", "SLC35F2",
           "QTMAN", "QTGAL", "PFKP", "HK2", "ACTB", "ALDH2")
FOLDS = 5
SHRINK = 0.5
LOG_LIMIT = math.log(4)


def groups(rows, field):
    out = defaultdict(list)
    for r in rows:
        if r[field]:
            out[r[field]].append(r)
    return out


def family_fold(component):
    return int(hashlib.sha256(component.encode()).hexdigest()[:16], 16) % FOLDS


def inputs():
    maintenance = FROZEN / "turnover/maintenance.csv.gz"
    abundance = FROZEN / "abundance/copies.csv.gz"
    transcripts = FROZEN / "transcripts/stocks.csv.gz"
    footprints = DATA / "mrna/arango_wt_footprints.csv.gz"
    families = SOURCE / "family_groups.csv.gz"
    ps = groups(read(maintenance), "gene")
    aa = {r["accession"]: float(r["aa"]) for r in read(abundance)}
    ms = {r["gene_symbol"]: float(r["fraction"]) * 580000 for r in read(transcripts)}
    fp = groups(read(footprints), "gene_symbol")
    fs = {r["gene_symbol"]: r for r in read(families)}
    rows, excluded = [], []
    for gene, protein in sorted(ps.items()):
        reason = None
        if len(protein) != 1:
            reason = "ambiguous_protein"
        elif gene.startswith("MT-"):
            reason = "mitochondrial_translation"
        elif protein[0]["accession"] not in aa or aa[protein[0]["accession"]] <= 0:
            reason = "missing_length"
        elif gene not in ms or ms[gene] <= 0:
            reason = "missing_unique_transcript_stock"
        elif float(protein[0]["synthesis_chains_h"]) <= 0:
            reason = "nonpositive_flux"
        if reason:
            excluded.append(dict(gene=gene, reason=reason))
            continue
        p = protein[0]
        length = aa[p["accession"]]
        footprint = fp.get(gene, [])
        tids = {r["ucsc_transcript"] for r in footprint}
        reps = {r["replicate"]: r for r in footprint}
        if not footprint:
            status = "absent"
        elif len(tids) != 1 or len(footprint) != 2 or set(reps) != {"1", "2"}:
            status = "ambiguous_transcript"
        elif abs(float(reps["1"]["cds_nt"]) / 3 / length - 1) > .05:
            status = "length_mismatch"
        elif min(float(reps[k]["rna_fpm"]) for k in ("1", "2")) <= 0:
            status = "no_rna_read"
        else:
            status = "eligible"
        r1 = float(reps["1"]["rpf_cds_fpm"]) if status == "eligible" else None
        r2 = float(reps["2"]["rpf_cds_fpm"]) if status == "eligible" else None
        observed = (r1 + r2) / 2 if r1 is not None else None
        if status == "eligible" and observed <= 0:
            status = "zero_footprint"
        component = fs.get(gene, {}).get("family_component", gene)
        rows.append(dict(gene=gene, accession=p["accession"], aa=length,
                         protein_copies=float(p["input_copies"]),
                         synthesis_chains_h=float(p["synthesis_chains_h"]),
                         protein_rate_status=p["source_status"],
                         total_templates=ms[gene], active_templates=ms[gene] * ACTIVE_FRACTION,
                         family_component=component, family_fold=family_fold(component),
                         footprint_status=status, rpf_rep1=r1, rpf_rep2=r2,
                         rpf_mean=observed))
    paths = (maintenance, abundance, transcripts, footprints, families)
    return rows, excluded, paths


def fit_beta(rows):
    """Robust log-share regression with free library-scale intercept."""
    if len(rows) < 10:
        raise ValueError("Insufficient development footprint overlap")
    x = np.log([r["total_templates"] / r["synthesis_chains_h"] for r in rows])
    x -= np.median(x)
    y = np.log([r["rpf_mean"] / (r["synthesis_chains_h"] * r["aa"]) for r in rows])
    fitted = least_squares(lambda p: y - p[0] - p[1] * x,
                           [float(np.median(y)), .5],
                           bounds=([-np.inf, 0], [np.inf, 1]),
                           loss="soft_l1", f_scale=math.log(2))
    return float(fitted.x[1])


def allocated(rows, beta=0, factors=None):
    result = allocate_with_prior(rows, beta=beta, factors=factors)
    return np.array([r["ribosomes"] for r in result["genes"]]), result["genes"]


def normalize(values, total):
    values = np.asarray(values, dtype=float)
    return values / values.sum() * total


def score(pred, obs):
    p = normalize(pred, 1e6)
    y = normalize(obs, 1e6)
    return fold(p, y)


def prediction_set(rows, beta, factors=None):
    base, _ = allocated(rows)
    total = float(base.sum())
    rna = normalize([r["total_templates"] * r["aa"] for r in rows], total)
    protein = normalize([r["protein_copies"] * r["aa"] for r in rows], total)
    hybrid, hybrid_info = allocated(rows, beta)
    rna_bounded, _ = allocated(rows, 1.0)
    shrunk, shrunk_info = allocated(rows, beta, factors)
    return dict(uniform=base, rna=rna, protein=protein, rna_bounded=rna_bounded,
                hybrid=hybrid, shrunk=shrunk), hybrid_info, shrunk_info


def cv(rows, training):
    """Hold all members of each named HGNC family component in one fold."""
    ix = np.array([i for i, r in enumerate(rows) if r["footprint_status"] == "eligible"])
    result, pooled = [], defaultdict(list)
    for f in range(FOLDS):
        train = [r for r in training if r["family_fold"] != f]
        beta = fit_beta(train)
        pred, _, _ = prediction_set(rows, beta)
        held = np.array([i for i in ix if rows[i]["family_fold"] == f])
        if not len(held):
            continue
        obs = np.array([rows[i]["rpf_mean"] for i in held])
        for method in ("uniform", "rna", "protein", "rna_bounded", "hybrid"):
            s = score(pred[method][held], obs)
            result.append(dict(fold=f, method=method, beta=beta, **s))
            # Each fold has its own unknown library scale.
            residual = np.log2(pred[method][held] / obs)
            pooled[method].extend((residual - np.median(residual)).tolist())
    pooled_summary = {m: dict(n=len(v), centered_median_abs_log2=float(np.median(np.abs(v))))
                      for m, v in pooled.items()}
    return result, pooled_summary


def freeze():
    if (DEST / "settings.json").exists():
        return verify_frozen()
    rows, excluded, paths = inputs()
    training = [r for r in rows if r["footprint_status"] == "eligible"]
    beta = fit_beta(training)
    hybrid, _ = allocated(rows, beta)
    residual = {r["gene"]: math.log(r["rpf_mean"] / hybrid[i])
                for i, r in enumerate(rows) if r["footprint_status"] == "eligible"}
    center = float(np.median(list(residual.values())))
    factors = {g: math.exp(SHRINK * min(LOG_LIMIT, max(-LOG_LIMIT, v-center)))
               for g, v in residual.items()}
    pred, hi, si = prediction_set(rows, beta, factors)
    cv_rows, cv_summary = cv(rows, training)
    uniform_error = cv_summary["uniform"]["centered_median_abs_log2"]
    hybrid_error = cv_summary["hybrid"]["centered_median_abs_log2"]
    by_fold = defaultdict(dict)
    for r in cv_rows:
        by_fold[r["fold"]][r["method"]] = r["centered_median_abs_log2"]
    wins = sum(v["hybrid"] < v["uniform"] for v in by_fold.values())
    default = "hybrid" if uniform_error - hybrid_error >= .1 and wins >= 4 else "uniform"
    forecasts = []
    for i, row in enumerate(rows):
        rec = dict(**row, correction_factor=factors.get(row["gene"], 1.0))
        for method, values in pred.items():
            rec[method + "_ribosomes"] = float(values[i])
        rec.update(hybrid_effective_aa_s=hi[i]["effective_elongation_aa_s"],
                   shrunk_effective_aa_s=si[i]["effective_elongation_aa_s"],
                   shrunk_packing_fraction=si[i]["packing_fraction"],
                   shrunk_capacity_exceeded=int(si[i]["capacity_exceeded"]))
        forecasts.append(rec)
    write(DEST / "forecasts.csv.gz", forecasts)
    write(DEST / "excluded.csv.gz", excluded)
    write(OUTDIR / "family_cv.csv", cv_rows)
    write_json(OUTDIR / "family_cv_summary.json", cv_summary)
    dev_scores = []
    idx = np.array([i for i, r in enumerate(rows) if r["footprint_status"] == "eligible"])
    obs = np.array([rows[i]["rpf_mean"] for i in idx])
    for method, values in pred.items():
        dev_scores.append(dict(method=method, **score(values[idx], obs)))
    dev_scores.append(dict(method="raw_footprint_in_sample", **score(obs, obs)))
    write(OUTDIR / "arango_retrospective.csv", dev_scores)
    settings = dict(
        beta=beta, shrink_log_weight=SHRINK, log_factor_limit=LOG_LIMIT,
        reference_aa_s=REFERENCE_AA_S, min_aa_s=MIN_AA_S, max_aa_s=MAX_AA_S,
        spacing_aa=SPACING_AA, assumed_active_fraction=ACTIVE_FRACTION,
        default_method=default,
        default_rule="Hybrid only if family-held-out centered median absolute log2 improves "
                     "by >=0.1 and wins >=4 of 5 folds. Otherwise uniform.",
        development="Arango 2018 WT CDS footprint FPM, mean of two replicates. "
                    "Unique transcript, CDS length within 5% of canonical, positive RNA and footprint.",
        model="Fixed protein synthesis flux. Reference ribosomes = flux/h × aa / (3600 × 6). "
              "Hybrid weights = reference × (RNA/flux)^beta. Shrunk adds bounded "
              "gene-specific log footprint residuals. Project onto speed bounds at fixed total.",
        footprint_residual="Median-centered log(observed / hybrid), clipped to ±ln(4), multiplied by 0.5.",
        capacity="10 aa spacing and 50% active templates are illustrative. Capacity violations "
                 "are reported. Optional strict enforcement raises on infeasibility.",
        scoring="Positive footprint shares on common unique support, normalized to sum 1. "
                "Zero footprints are nondetections. Family folds are HGNC named-family "
                "connected components, with ungrouped genes as singleton components.",
        holdout="Park 2016 GSE79664 asynchronous RNA GSM2100594/595, ribosome "
                "GSM2100601/602. No synchronized samples. Release requires parent authorization.",
        source_sha256={str(p.relative_to(FROZEN.parent)): digest(p) for p in paths},
        coverage=dict(eligible_rows=len(rows), excluded_rows=len(excluded),
                      footprint_status=dict(Counter(r["footprint_status"] for r in rows))),
        frozen_sha256={name: digest(DEST / name) for name in ("forecasts.csv.gz", "excluded.csv.gz")})
    write_json(DEST / "settings.json", settings)
    return settings


def verify_frozen():
    settings = json.loads((DEST / "settings.json").read_text())
    for name, sha in settings["frozen_sha256"].items():
        if digest(DEST / name) != sha:
            raise ValueError("Frozen allocation forecast changed: " + name)
    return settings


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("development",))
    parser.parse_args()
    settings = freeze()
    print("Frozen allocation", settings["coverage"], "default", settings["default_method"])
