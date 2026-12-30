"""Generate the reference RNA budget and a sealed-study forecast.

Run PYTHONPATH=src:. python -B -m calibration.hela.messages freeze
No target-study data are read by this command.
"""
import csv
import gzip
import io
import json
import math
from pathlib import Path
import sys

import numpy as np

from runs.hela.expression import Program, ExpressionConfig
from runs.hela.context import Context
from runs.hela import metabolism as met
from runs.hela.messages import MessageProgram
from runs.hela.rna_decay import (
    conditional_intrinsic_loss, MEDIAN_APPARENT_H_INV, EXPLORATORY_WEIGHT,
)
from runs.hela.transcripts import SOURCE_GROWTH_H_INV, _stocks
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent
FROZEN = ROOT / "frozen/messages"
OUT = ROOT / "outputs/messages"
SOURCE = ROOT / "frozen/rna_decay/forecast.csv.gz"
TIMES = (0, 1, 2, 3, 4, 5, 6)
LN2 = math.log(2)


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with path.open("wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
                with io.TextIOWrapper(z, newline="") as f:
                    w = csv.DictWriter(f, fieldnames=fields)
                    w.writeheader()
                    w.writerows(rows)
    else:
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)


def reference():
    config = ExpressionConfig()
    program = Program(Context(), config, extra=met.EXTRA,
                      active_overrides=(("MDH1", max(config.active_fraction, met.MDH1_MIN)),))
    msg = MessageProgram(program)
    loss = msg.loss
    median = max(0, MEDIAN_APPARENT_H_INV - SOURCE_GROWTH_H_INV)
    shrunk = loss.copy()
    for i, gene in enumerate(program.genes):
        candidate = conditional_intrinsic_loss(
            gene, gene_weight=EXPLORATORY_WEIGHT, capped="bound")
        if candidate is not None:
            shrunk[i] = candidate
    return program, msg, median, shrunk


def budget():
    p, m, median, shrunk = reference()
    rows = []
    for policy, loss in (("current", m.loss), ("generic", np.full_like(m.loss, median)),
                         ("shrunk_0.86", shrunk)):
        for growth in (0.0, p.c.growth, LN2 / 20):
            for source_growth in (SOURCE_GROWTH_H_INV,):
                # Compare policies at the same stock and reference growth.
                birth = m.copies * (loss + m.reference_growth)
                deg = m.copies * loss
                dil = m.copies * growth
                rows.append(dict(policy=policy, growth_h_inv=growth,
                    source_growth_h_inv=source_growth, templates=m.copies.sum(),
                    synthesis_copies_h=birth.sum(), degradation_copies_h=deg.sum(),
                    dilution_copies_h=dil.sum(),
                    synthesis_relative_to_generic=birth.sum() /
                    (m.copies * (median + m.reference_growth)).sum(),
                    nt_h_at_2000nt=birth.sum() * 2000,
                    nt_h_at_1500nt=birth.sum() * 1500,
                    nt_h_at_3000nt=birth.sum() * 3000))
    write_csv(OUT / "budget.csv", list(rows[0]), rows)
    rows = []
    for i, gene in enumerate(p.names):
        for policy, loss in (("current", m.loss[i]), ("generic", median),
                             ("shrunk_0.86", shrunk[i])):
            k = loss + m.reference_growth
            for hours in (6, 24):
                for factor in (0.0, 0.5):
                    # Step changes transcription only, at fixed reference growth.
                    end = factor + (1-factor) * math.exp(-k * hours)
                    rows.append(dict(gene=gene, policy=policy,
                        reference_copies=m.copies[i], active_copies=m.copies[i]*m.active_fraction[i],
                        intrinsic_h_inv=loss, apparent_h_inv=k,
                        basal_synthesis_copies_h=m.copies[i]*k,
                        transcription_factor=factor, hours=hours,
                        normalized_templates=end,
                        normalized_active_copies=m.copies[i]*m.active_fraction[i]*end))
    write_csv(OUT / "cohort_steps.csv", list(rows[0]), rows)


def freeze():
    stocks = _stocks()
    with gzip.open(SOURCE, "rt", newline="") as f:
        source = list(csv.DictReader(f))
    rows = []
    for r in source:
        gene = r["gene_symbol"]
        if gene not in stocks or r["capped"] != "0":
            continue
        k = float(r["predicted_apparent_h_inv"])
        if not math.isfinite(k) or k <= 0:
            continue
        median = float(r["median_apparent_h_inv"])
        rows.append(dict(gene_symbol=gene, source_apparent_h_inv=k,
            source_intrinsic_h_inv=max(0., k-SOURCE_GROWTH_H_INV),
            baseline_apparent_h_inv=median,
            **{f"log2_relative_{t}h": -(k-median)*t/LN2 for t in TIMES}))
    write_csv(FROZEN / "wu_forecast.csv.gz", list(rows[0]), rows)
    (FROZEN / "settings.json").write_text(json.dumps(dict(
        target="Wu et al. GSE126520 HeLa actinomycin D, 0–6 h",
        eligible="Unique positive uncapped Arango WT symbol intersecting positive Nagaraj stocks",
        n=len(rows), times_h=TIMES,
        prediction="log2 fold change relative to a median-rate transcript, -(k_i-k_median)*t/ln(2)",
        baseline="Median-rate transcript, zero relative log2 fold change",
        source_growth_h_inv=SOURCE_GROWTH_H_INV,
        primary="Within-time median-centered log2 fold change on matched genes; no absolute RNA inference",
        exclusions="Missing or nonpositive target values; nonunique IDs; no target data inspected"
    ), indent=2) + "\n")
    budget()



HELA_COLUMNS = ("hela_0h_A", "hela_0h_B", "hela_1h_A", "hela_2h_A",
                "hela_3h_A", "hela_4h_A", "hela_5h_A", "hela_6h_A", "hela_6h_B")


def read_rows(path):
    with gzip.open(path, "rt", newline="") as f:
        return list(csv.DictReader(f))


def release(path):
    """Extract only the frozen eligible HeLa observations from the GEO file."""
    import hashlib
    import collections
    forecast = read_rows(FROZEN / "wu_forecast.csv.gz")
    stocks = _stocks()
    by_id = collections.defaultdict(list)
    for row in forecast:
        gene = row["gene_symbol"]
        by_id[stocks[gene]["source_ensembl_ids"]].append(gene)
    source = read_rows(Path(path))
    rows = []
    for r in source:
        genes = by_id.get(r["GeneID"], [])
        if len(genes) != 1:
            continue
        rows.append(dict(gene_symbol=genes[0], ensembl_gene_id=r["GeneID"],
                         target_name=r["Name"], **{c:r[c] for c in HELA_COLUMNS}))
    rows.sort(key=lambda r:r["gene_symbol"])
    write_csv(ROOT / "data/messages/wu_hela_timecourse.csv.gz", list(rows[0]), rows)
    digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    (OUT / "release.json").write_text(json.dumps(dict(
        archive_sha256=digest, source_rows=len(source),
        frozen_rows=len(forecast), matched_unique_ensembl=len(rows),
        target_symbol_disagreements=sum(r["gene_symbol"] != r["target_name"] for r in rows),
        duplicated_source_ids=sum(len(v)>1 for v in by_id.values()),
        columns=HELA_COLUMNS), indent=2) + "\n")
    score()


def score():
    forecast = {r["gene_symbol"]:r for r in read_rows(FROZEN / "wu_forecast.csv.gz")}
    observed = read_rows(ROOT / "data/messages/wu_hela_timecourse.csv.gz")
    times = {1:("hela_1h_A",), 2:("hela_2h_A",), 3:("hela_3h_A",),
             4:("hela_4h_A",), 5:("hela_5h_A",), 6:("hela_6h_A","hela_6h_B")}
    def mean_log(row, cols):
        try:
            x = [float(row[c]) for c in cols]
            return np.mean(np.log2(x)) if all(math.isfinite(v) and v>0 for v in x) else None
        except (ValueError, TypeError):
            return None
    summaries = []
    details = []
    for t, cols in times.items():
        matched = []
        for row in observed:
            base = mean_log(row, ("hela_0h_A","hela_0h_B"))
            end = mean_log(row, cols)
            if base is None or end is None:
                continue
            gene = row["gene_symbol"]
            matched.append((gene, end-base, float(forecast[gene][f"log2_relative_{t}h"])))
        a = np.array([v[1] for v in matched])
        p = np.array([v[2] for v in matched])
        # Both values are centered on exactly the same matched genes.
        a -= np.median(a)
        p -= np.median(p)
        for method, predicted in (("gene_specific",p), ("median_rate",np.zeros_like(p))):
            error = predicted-a
            summaries.append(dict(hours=t, method=method, n=len(a),
                excluded_nonpositive_or_missing=len(observed)-len(a),
                mean_abs_log2=float(np.mean(np.abs(error))),
                rmse_log2=float(np.sqrt(np.mean(error**2))),
                spearman=float(spearmanr(predicted,a).statistic)
                    if np.ptp(predicted)>0 else "",
                median_abs_log2=float(np.median(np.abs(error)))))
        for (gene, _, _), actual, pred in zip(matched, a, p, strict=True):
            details.append(dict(gene_symbol=gene, hours=t,
                                observed_centered_log2=actual,
                                predicted_centered_log2=pred))
    write_csv(OUT / "wu_scores.csv", list(summaries[0]), summaries)
    write_csv(OUT / "wu_matched.csv.gz", list(details[0]), details)


def diagnostics():
    """Post-release context and source-growth sensitivity, without refitting."""
    p, m, median, _ = reference()
    stocks = _stocks()
    sensitivity = []
    for source_growth in (0.0, LN2/30, SOURCE_GROWTH_H_INV, LN2/20):
        apparent = np.full(len(p.names), MEDIAN_APPARENT_H_INV)
        for i, gene in enumerate(p.genes):
            apparent[i] = float(stocks[gene]["loss_h_inv"])
        intrinsic = np.maximum(0.0, apparent-source_growth)
        for growth in (0.0, m.reference_growth):
            k = intrinsic + growth
            sensitivity.append(dict(source_growth_h_inv=source_growth,
                model_growth_h_inv=growth,
                intrinsic_degradation_copies_h=float(m.copies @ intrinsic),
                balanced_synthesis_copies_h=float(m.copies @ (intrinsic+m.reference_growth)),
                shutdown_remaining_6h=float(m.copies @ np.exp(-6*k) / m.copies.sum()),
                shutdown_remaining_24h=float(m.copies @ np.exp(-24*k) / m.copies.sum())))
    write_csv(OUT / "source_growth_sensitivity.csv", list(sensitivity[0]), sensitivity)
    matched = read_rows(OUT / "wu_matched.csv.gz")
    at6 = {r["gene_symbol"]:r for r in matched if r["hours"] == "6"}
    cohorts = []
    for i, gene in enumerate(p.genes):
        r = at6.get(gene)
        cohorts.append(dict(gene=gene, reference_copies=m.copies[i],
            intrinsic_h_inv=m.loss[i], source_status=stocks[gene]["decay_status"],
            observed_6h_centered_log2=r["observed_centered_log2"] if r else "",
            forecast_6h_centered_log2=r["predicted_centered_log2"] if r else "",
            target_status="matched_positive" if r else "outside_frozen_or_nonpositive"))
    write_csv(OUT / "explicit_cohorts.csv", list(cohorts[0]), cohorts)


def crossfit():
    """Exploratory family-held-out rate shrinkage on the Wu intervention.

    Fit the log-rate weight at 6 h only. Center each training and held-out
    comparison using training-fold medians. The fixed 0.86 weight was learned
    on Hochstoeger, independently of this study.
    """
    import hashlib
    import re
    frozen = {r["gene_symbol"]:r for r in read_rows(FROZEN / "wu_forecast.csv.gz")}
    rows = read_rows(ROOT / "data/messages/wu_hela_timecourse.csv.gz")
    genes = [r["gene_symbol"] for r in rows]
    k = np.array([float(frozen[g]["source_apparent_h_inv"]) for g in genes])
    med = MEDIAN_APPARENT_H_INV
    folds = np.array([int(hashlib.sha256((re.sub(r"[0-9]+[A-Z]*$", "",g) or g)
                        .encode()).hexdigest()[:12],16)%5 for g in genes])
    def number(x):
        try:
            return float(x)
        except (TypeError, ValueError):
            return np.nan
    values = np.array([[number(r[c]) for c in HELA_COLUMNS] for r in rows])
    valid = np.isfinite(values) & (values > 0)
    logs = np.full_like(values, np.nan)
    logs[valid] = np.log2(values[valid])
    base = np.mean(logs[:,:2],axis=1)
    observed = {t: np.mean(logs[:,cols],axis=1)-base for t,cols in
                {1:[2],2:[3],3:[4],4:[5],5:[6],6:[7,8]}.items()}
    coverage = []
    for i,c in enumerate(HELA_COLUMNS):
        v = values[:,i]
        coverage.append(dict(column=c, total=len(v), zero=int(np.sum(v==0)),
            negative=int(np.sum(v<0)), nonfinite=int(np.sum(~np.isfinite(v))),
            positive=int(valid[:,i].sum())))
    write_csv(OUT / "wu_coverage.csv", list(coverage[0]), coverage)
    grid = np.arange(101)/100
    lambdas = {}
    y6 = observed[6]
    for fold in range(5):
        train = (folds != fold) & np.isfinite(y6)
        a = y6[train]
        a = a-np.median(a)
        candidate = -6/LN2 * med * (k[train,None]/med)**grid[None,:]
        candidate -= np.median(candidate,axis=0)
        err = np.mean(np.abs(candidate-a[:,None]),axis=0)
        lambdas[str(fold)] = float(grid[np.argmin(err)])
    scores = []
    details = []
    for t,y in observed.items():
        for method in ("raw_gene", "median_rate", "fixed_0.86", "wu_family_oof"):
            prediction = np.full(len(k),np.nan)
            uncentered = np.full(len(k),np.nan)
            centered_y = np.full(len(k),np.nan)
            for fold in range(5):
                train = (folds != fold) & np.isfinite(y)
                held = (folds == fold) & np.isfinite(y)
                weight = {"raw_gene":1., "median_rate":0., "fixed_0.86":EXPLORATORY_WEIGHT,
                          "wu_family_oof":lambdas[str(fold)]}[method]
                pred = -t/LN2 * med * (k/med)**weight
                prediction[held] = pred[held]-np.median(pred[train])
                uncentered[held] = pred[held]
                centered_y[held] = y[held]-np.median(y[train])
            keep = np.isfinite(prediction)
            e = prediction[keep]-centered_y[keep]
            raw_e = uncentered[keep]-y[keep]
            scores.append(dict(hours=t, method=method, n=int(keep.sum()),
                excluded=len(y)-int(keep.sum()), centered_mae=float(np.mean(np.abs(e))),
                centered_rmse=float(np.sqrt(np.mean(e**2))),
                raw_fpkm_log2_mae=float(np.mean(np.abs(raw_e))),
                raw_fpkm_log2_rmse=float(np.sqrt(np.mean(raw_e**2))),
                no_change_raw_fpkm_mae=float(np.mean(np.abs(y[keep])))))
            if t==6 and method=="wu_family_oof":
                for i in np.flatnonzero(keep):
                    details.append(dict(gene_symbol=genes[i], fold=int(folds[i]),
                        fitted_weight=lambdas[str(folds[i])],
                        observed_raw_log2_fpkm=y[i], observed_centered_log2=centered_y[i],
                        predicted_centered_log2=prediction[i]))
    write_csv(OUT / "wu_crossfit_scores.csv", list(scores[0]), scores)
    write_csv(OUT / "wu_crossfit_6h.csv.gz", list(details[0]), details)
    (OUT / "wu_crossfit.json").write_text(json.dumps(dict(
        weights=lambdas, fixed_weight=EXPLORATORY_WEIGHT,
        fitting="Five symbol-stem folds, SHA256 modulo 5; fit 6h centered MAE on training genes, grid 0 to 1 step .01",
        scoring="Within each fold and time subtract training median from both predictions and observations. Raw FPKM log ratios are also scored without centering.",
        caveat="Intervention and relative FPKM are distinct from absolute intrinsic loss. Folds do not separate all biological dependencies. Wu fits are exploratory and require another study for transfer."
    ),indent=2)+"\n")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["freeze"]:
        freeze()
    elif len(args) == 2 and args[0] == "release":
        release(args[1])
    elif args == ["score"]:
        score()
    elif args == ["diagnostics"]:
        diagnostics()
    elif args == ["crossfit"]:
        crossfit()
    else:
        raise SystemExit("Usage: python -m calibration.hela.messages freeze | release FILE | score | diagnostics | crossfit")
