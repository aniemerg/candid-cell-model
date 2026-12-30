"""Freeze Arango WT rates before independent Hochstoeger WT SLAM-seq release.

Run with python -B -m calibration.hela.rna_decay freeze, then after authorization
run the separately implemented release command. No target data are read here.
"""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics

from runs.hela.turnover import GROWTH_H_INV
from .measures import DATA, FROZEN, OUT, digest, read, write, write_json

SOURCE = DATA / "mrna/arango_wt_half_lives.csv.gz"
DEST = FROZEN / "rna_decay"
DATA_DIR = DATA / "rna_decay"
OUTPUT = OUT / "rna_decay"
COHORTS = {
    "queuosine": ("QTRT1", "QTRT2", "QNG1", "SLC35F2", "QTMAN", "QTGAL"),
    "trna": (
        "TRMT1",
        "TRMT2A",
        "TRMT6",
        "TRMT61A",
        "WARS1",
        "YARS1",
        "KARS1",
        "AARS1",
        "EPRS1",
        "QARS1",
    ),
    "energy": ("LDHA", "SLC2A1", "PFKP", "HK1", "HK2", "GAPDH", "PKM", "ATP5F1A", "ATP5F1B"),
    "redox": ("ALDH2", "G6PD", "GSR", "TXN", "TXNRD1", "PRDX1", "SOD1"),
    "structure": ("ACTB", "ACTG1", "TUBB", "TUBA1B", "VIM", "RPLP0", "RPS6"),
}


def freeze():
    DEST.mkdir(parents=True, exist_ok=True)
    if (DEST / "settings.json").exists():
        return verify()
    rows = read(SOURCE)
    counts = Counter(r["gene_symbol"] for r in rows if r["gene_symbol"])
    predictions = []
    for r in rows:
        symbol = r["gene_symbol"]
        if not symbol or counts[symbol] != 1 or not r["wt_half_life_h"]:
            continue
        h = float(r["wt_half_life_h"])
        if not math.isfinite(h) or h <= 0:
            continue
        cap = r["reported_at_24h_cap"] == "1"
        predictions.append(
            dict(
                gene_symbol=symbol,
                source_gene=r["source_gene"],
                source_half_life_h=h,
                source_r2=float(r["regression_r2"]),
                capped=int(cap),
                predicted_apparent_h_inv=math.log(2) / h,
            )
        )
    eligible = [r["predicted_apparent_h_inv"] for r in predictions if not r["capped"]]
    median = statistics.median(eligible)
    cohorts = {gene: name for name, genes in COHORTS.items() for gene in genes}
    for r in predictions:
        k = r["predicted_apparent_h_inv"]
        r.update(
            median_apparent_h_inv=median,
            predicted_intrinsic_h_inv=max(0.0, k - GROWTH_H_INV),
            median_intrinsic_h_inv=max(0.0, median - GROWTH_H_INV),
            cohort=cohorts.get(r["gene_symbol"], "other"),
        )
    predictions.sort(key=lambda r: r["gene_symbol"])
    write(DEST / "forecast.csv.gz", predictions)
    write_json(
        DEST / "settings.json",
        {
            "source": "Arango 2018 WT BRIC apparent half-lives, source R2 >= 0.8; 24h cap is censored",
            "target": "Hochstoeger et al. 2024 HeLa-11ht WT SLAM-seq Table S4, independent study",
            "target_context": "canonical and 5-prime TOP reporter WT clones, n=2; no KO",
            "matching": "Unique HGNC symbol in Arango and target; reject ambiguous/duplicate symbols. "
            "Primary requires uncapped positive Arango half-life and positive finite WT target estimates.",
            "comparison": "Apparent rates ln(2)/half_life_h. Average target rates across WT clones per gene. "
            "Equal gene weights, same matched genes for gene-specific and median predictions.",
            "growth": "No source-specific doubling rate reported for target. Primary compares apparent rates. "
            "Conditional intrinsic = max(0, apparent - borrowed ln(2)/24.67h); do not subtract twice.",
            "target_filter": "Published R2 >= 0.75 in all conditions, pseudogenes excluded. "
            "Selection depends on KO data too, which may bias WT coverage.",
            "baseline": "Median of unique positive uncapped Arango apparent rates, fixed before target release",
            "source_growth_h_inv": GROWTH_H_INV,
            "median_apparent_h_inv": median,
            "source_sha256": digest(SOURCE),
            "forecast_sha256": digest(DEST / "forecast.csv.gz"),
            "n_forecast": len(predictions),
            "n_uncapped": len(eligible),
            "exposure": "Read article methods and reported global median ~4h; no target table values inspected.",
        },
    )


def verify():
    settings = json.loads((DEST / "settings.json").read_text())
    if digest(DEST / "forecast.csv.gz") != settings["forecast_sha256"]:
        raise ValueError("Frozen forecast changed")
    return settings


def positive(value):
    try:
        x = float(value)
        return x if math.isfinite(x) and x > 0 else None
    except (ValueError, TypeError):
        return None


def rate_metrics(predicted, observed):
    import numpy as np
    from scipy.stats import spearmanr

    p, y = np.asarray(predicted), np.asarray(observed)
    log = np.log2(p / y)
    return dict(
        n=len(p),
        mean_abs_log2=float(np.abs(log).mean()),
        median_abs_log2=float(np.median(np.abs(log))),
        median_fold=float(2 ** np.median(np.abs(log))),
        mean_abs_rate_h_inv=float(np.abs(p - y).mean()),
        median_log2_bias=float(np.median(log)),
        spearman=float(spearmanr(p, y).statistic)
        if len(p) > 2 and np.ptp(p) > 0 and np.ptp(y) > 0
        else None,
    )


def release():
    settings = verify()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    forecast = read(DEST / "forecast.csv.gz")
    target = read(DATA_DIR / "hochstoeger_wt_half_lives.csv.gz")
    counts = Counter(r["gene_symbol"] for r in target if r["gene_symbol"])
    by_symbol = {
        r["gene_symbol"]: r for r in target if r["gene_symbol"] and counts[r["gene_symbol"]] == 1
    }
    matched = []
    for p in forecast:
        if p["capped"] != "0":
            continue
        symbol = p["gene_symbol"]
        y = by_symbol.get(symbol)
        if not y:
            continue
        h1, h2 = positive(y["wt_canon_half_h"]), positive(y["wt_top_half_h"])
        r1, r2 = positive(y["wt_canon_r2"]), positive(y["wt_top_r2"])
        if not h1 or not h2 or not r1 or not r2 or min(r1, r2) < 0.75:
            continue
        k1, k2 = math.log(2) / h1, math.log(2) / h2
        matched.append(
            dict(
                gene_symbol=symbol,
                ensembl_id=y["ensembl_id"],
                gene_type=y["gene_type"],
                cohort=p["cohort"],
                predicted_h_inv=float(p["predicted_apparent_h_inv"]),
                median_h_inv=float(p["median_apparent_h_inv"]),
                target_canon_h_inv=k1,
                target_top_h_inv=k2,
                target_h_inv=(k1 + k2) / 2,
            )
        )
    import numpy as np
    import re

    # A conservative symbol-stem grouping keeps common numbered gene families
    # together. It cannot capture all pathway or genomic dependencies.
    def family(symbol):
        stem = re.sub(r"[0-9]+[A-Z]*$", "", symbol)
        return stem or symbol

    for row in matched:
        group = family(row["gene_symbol"])
        fold = int(hashlib.sha256(group.encode()).hexdigest()[:12], 16) % 5
        row.update(family=group, fold=fold)
    p = np.array([r["predicted_h_inv"] for r in matched])
    m = np.array([r["median_h_inv"] for r in matched])
    y = np.array([r["target_h_inv"] for r in matched])
    fold = np.array([r["fold"] for r in matched])

    def fit(mask):
        grid = np.arange(101) / 100
        curves = np.log2(m[mask, None]) + grid[None, :] * np.log2(p[mask, None] / m[mask, None])
        err = np.abs(curves - np.log2(y[mask, None])).mean(axis=0)
        return float(grid[np.argmin(err)])

    oof = np.empty_like(p)
    lambdas = {}
    for k in range(5):
        train, held = fold != k, fold == k
        lam = fit(train)
        lambdas[str(k)] = lam
        oof[held] = m[held] * (p[held] / m[held]) ** lam
    full_lambda = fit(np.ones(len(p), dtype=bool))
    for i, r in enumerate(matched):
        r["out_of_fold_shrunk_h_inv"] = float(oof[i])
    write(OUTPUT / "matched.csv.gz", matched)
    scores = {
        "raw": rate_metrics(p, y),
        "median": rate_metrics(m, y),
        "family_held_out_shrinkage": rate_metrics(oof, y),
        "target_clone_concordance": rate_metrics(
            [r["target_canon_h_inv"] for r in matched], [r["target_top_h_inv"] for r in matched]
        ),
    }
    growth = {}
    for mu in (0.0, GROWTH_H_INV, math.log(2) / 20, math.log(2) / 30):
        pi, mi, yi = (np.maximum(0.0, a - mu) for a in (p, m, y))
        growth[f"{mu:.8f}"] = dict(
            raw_mae_h_inv=float(np.abs(pi - yi).mean()),
            median_mae_h_inv=float(np.abs(mi - yi).mean()),
            target_floored=int((y < mu).sum()),
            predicted_floored=int((p < mu).sum()),
        )
    cohorts = []
    for cohort, genes in COHORTS.items():
        for gene in genes:
            row = next((r for r in matched if r["gene_symbol"] == gene), None)
            cohorts.append(
                dict(
                    cohort=cohort,
                    gene_symbol=gene,
                    status="matched" if row else "not_in_primary_match",
                    raw_h_inv=row["predicted_h_inv"] if row else "",
                    median_h_inv=row["median_h_inv"] if row else "",
                    target_h_inv=row["target_h_inv"] if row else "",
                    held_out_shrunk_h_inv=row["out_of_fold_shrunk_h_inv"] if row else "",
                )
            )
    write(OUTPUT / "cohorts.csv", cohorts)
    write_json(
        OUTPUT / "summary.json",
        dict(
            source_settings_sha256=digest(DEST / "settings.json"),
            target_sha256=digest(DATA_DIR / "hochstoeger_wt_half_lives.csv.gz"),
            n_target_rows=len(target),
            n_forecast=settings["n_forecast"],
            n_matched=len(matched),
            scores=scores,
            conditional_intrinsic=growth,
            revision=dict(
                method="Log-rate shrinkage to fixed Arango median; minimize mean absolute log2 error on training genes",
                group="Five folds by SHA256 of symbol stem after removing terminal digits and letters",
                lambdas=lambdas,
                all_target_fitted_lambda=full_lambda,
                limitation="Post-release exploratory within-study family split, not an independent validation. "
                "The all-target coefficient is fitted and requires a new study for evaluation.",
            ),
        ),
    )
    write_json(
        DEST / "revision_candidate.json",
        dict(
            shrinkage_gene_weight=full_lambda,
            median_apparent_h_inv=settings["median_apparent_h_inv"],
            status="Exploratory fit to Hochstoeger WT; evaluated only with family-grouped cross-fitting",
            source_forecast_sha256=settings["forecast_sha256"],
        ),
    )


def cohort_identity():
    """Supplementary coverage audit, including censored and renamed genes.

    This does not change the locked exact-symbol comparison.
    """
    source = {r["gene_symbol"]: r for r in read(DEST / "forecast.csv.gz")}
    target = read(DATA_DIR / "hochstoeger_wt_half_lives.csv.gz")
    stocks = read(FROZEN / "transcripts/stocks.csv.gz")
    by_symbol, by_id, ids = {}, {}, {}
    for r in target:
        by_symbol.setdefault(r["gene_symbol"], []).append(r)
        by_id.setdefault(r["ensembl_id"].split(".")[0], []).append(r)
    for r in stocks:
        ids[r["gene_symbol"]] = r["source_ensembl_ids"].split(".")[0]
    rows = []
    for cohort, genes in COHORTS.items():
        for gene in genes:
            p = source.get(gene)
            matches = by_symbol.get(gene, [])
            match_type = "exact_symbol"
            if not matches:
                matches = by_id.get(ids.get(gene, ""), [])
                match_type = "source_ensembl_id"
            q = matches[0] if len(matches) == 1 else None
            status = (
                "source_missing"
                if not p
                else "target_missing_or_ambiguous"
                if not q
                else "source_censored"
                if p["capped"] == "1"
                else "exact_match"
                if match_type == "exact_symbol"
                else "id_linked_secondary_only"
            )
            h1 = positive(q["wt_canon_half_h"]) if q else None
            h2 = positive(q["wt_top_half_h"]) if q else None
            rows.append(
                dict(
                    cohort=cohort,
                    gene_symbol=gene,
                    status=status,
                    target_symbol=q["gene_symbol"] if q else "",
                    target_ensembl=q["ensembl_id"] if q else "",
                    source_capped=p["capped"] if p else "",
                    source_half_h=p["source_half_life_h"] if p else "",
                    source_rate_bound_or_point=p["predicted_apparent_h_inv"] if p else "",
                    target_rate_h_inv=(math.log(2) / h1 + math.log(2) / h2) / 2
                    if h1 and h2
                    else "",
                )
            )
    write(OUTPUT / "cohort_identity.csv", rows)


def identity_diagnostic():
    """Check exact-symbol matches against independently available Ensembl IDs.

    The Nagaraj symbol-to-ID crosswalk is an additional check, not a new
    inclusion criterion for the predeclared primary score.
    """
    stocks = read(FROZEN / "transcripts/stocks.csv.gz")
    ids = {
        r["gene_symbol"]: r["source_ensembl_ids"].split(".")[0]
        for r in stocks
        if ";" not in r["source_ensembl_ids"]
    }
    matched = read(OUTPUT / "matched.csv.gz")
    statuses = Counter()
    verified, conflicts = [], []
    for r in matched:
        source_id = ids.get(r["gene_symbol"])
        target_id = r["ensembl_id"].split(".")[0]
        status = (
            "no_crosswalk"
            if not source_id
            else "same_id"
            if source_id == target_id
            else "different_id"
        )
        statuses[status] += 1
        if status == "same_id":
            verified.append(r)
        elif status == "different_id":
            conflicts.append(
                dict(gene_symbol=r["gene_symbol"], source_id=source_id, target_id=target_id)
            )
    y = [float(r["target_h_inv"]) for r in verified]
    p = [float(r["predicted_h_inv"]) for r in verified]
    m = [float(r["median_h_inv"]) for r in verified]
    write_json(
        OUTPUT / "identity_diagnostic.json",
        dict(
            counts=dict(statuses),
            conflicts=conflicts,
            same_id_raw=rate_metrics(p, y),
            same_id_median=rate_metrics(m, y),
            limitation="Post-release diagnostic using the Nagaraj gene-symbol crosswalk; "
            "not the original Arango annotation and not a change to the primary score.",
        ),
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=("freeze", "release"))
    args = parser.parse_args()
    if args.action == "freeze":
        freeze()
    else:
        release()
        cohort_identity()
        identity_diagnostic()


if __name__ == "__main__":
    main()
