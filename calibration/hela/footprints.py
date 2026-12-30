"""Fit and freeze exploratory HeLa relative footprint observation models.

Arango and Park have already been examined. The Guo study is reserved until
forecasts are frozen and its release is explicitly authorized.
"""
import argparse
from collections import Counter, defaultdict
import json
import math

import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr

from runs.hela.footprints import (
    LENGTH_REFERENCE_AA, feasibility, footprint_shares, log_features,
    shares_with_model,
)
from .allocation import TARGETS
from .measures import DATA, FROZEN, OUT, digest, read, write, write_json

DEST = FROZEN / "footprints"
OUTDIR = OUT / "footprints"
SOURCE = DATA / "footprints"
METHODS = ("reference", "rna", "blend", "length", "gene")
DELTA = math.log(2)
RIDGE = .01
LOG_LIMIT = math.log(4)


def inputs():
    parent = FROZEN / "allocation/forecasts.csv.gz"
    park = OUT / "allocation/transfer_genes.csv.gz"
    rows = read(parent)
    park_rows = read(park)
    park_map = {r["gene"]: r for r in park_rows}
    if len(park_map) != len(park_rows):
        raise ValueError("Duplicate Park genes")
    genes = []
    studies = {"arango": [], "park": []}
    for r in rows:
        rec = dict(gene=r["gene"], accession=r["accession"], aa=float(r["aa"]),
                   synthesis_chains_h=float(r["synthesis_chains_h"]),
                   total_templates=float(r["total_templates"]),
                   active_templates=float(r["active_templates"]),
                   family_fold=int(r["family_fold"]))
        genes.append(rec)
        if r["footprint_status"] == "eligible":
            studies["arango"].append((rec, float(r["rpf_mean"])))
        p = park_map.get(r["gene"])
        if p and p["status"] == "matched" and float(p["rpf_share"]) > 0:
            studies["park"].append((rec, float(p["rpf_share"])))
    return genes, studies, (parent, park)


def robust_variance(values):
    a = np.asarray(values)
    return float((1.4826 * np.median(np.abs(a - np.median(a)))) ** 2)


def fit(studies, length=True):
    """Huber log-count fit with an independent intercept for each library."""
    names = sorted(studies)
    unique = {r["gene"]: r for pairs in studies.values() for r, _ in pairs}
    if len(unique) < 10:
        raise ValueError("Insufficient observations")
    x_center = float(np.median([math.log(r["total_templates"] / r["synthesis_chains_h"])
                                for r in unique.values()]))
    blocks = []
    for name in names:
        pairs = studies[name]
        features = np.array([log_features(r, x_center) for r, _ in pairs])
        n0, x, z = features.T
        y = np.log([v for _, v in pairs]) - np.log(n0)
        blocks.append((x, z, y))
    # A free intercept absorbs each source's depth and units.
    initial = [float(np.median(y)) for _, _, y in blocks] + [.5] + ([0.] if length else [])
    bounds = [(None, None)] * len(names) + [(0., 1.)] + ([(-1.5, 1.5)] if length else [])

    def objective(p):
        beta = p[len(names)]
        gamma = p[-1] if length else 0.
        loss = RIDGE * (beta ** 2 + gamma ** 2)
        grad = np.zeros(len(p))
        grad[len(names)] = 2 * RIDGE * beta
        if length:
            grad[-1] = 2 * RIDGE * gamma
        for i, (x, z, y) in enumerate(blocks):
            e = p[i] + beta * x + gamma * z - y
            ae = np.abs(e)
            loss += np.mean(np.where(ae <= DELTA, .5 * e * e,
                                     DELTA * (ae - .5 * DELTA))) / len(names)
            d = np.clip(e, -DELTA, DELTA) / (len(e) * len(names))
            grad[i] = d.sum()
            grad[len(names)] += d @ x
            if length:
                grad[-1] += d @ z
        return float(loss), grad

    result = minimize(objective, initial, jac=True, bounds=bounds, method="L-BFGS-B",
                      options={"maxiter": 500, "ftol": 1e-12})
    if not result.success:
        raise RuntimeError("Footprint fit failed: " + result.message)
    p = result.x
    return dict(beta=float(p[len(names)]), gamma=float(p[-1]) if length else 0.,
                x_center=x_center, intercepts={name: float(p[i]) for i, name in enumerate(names)})


def gene_effects(studies, model):
    """Empirical partial pooling across studies, with bounded log effects."""
    residuals = defaultdict(list)
    by_study = {}
    for name, pairs in studies.items():
        intercept = model["intercepts"][name]
        vals = {}
        for r, obs in pairs:
            n0, x, z = log_features(r, model["x_center"])
            vals[r["gene"]] = math.log(obs / n0) - intercept - model["beta"] * x - model["gamma"] * z
        center = float(np.median(list(vals.values())))
        by_study[name] = {g: v - center for g, v in vals.items()}
        for g, v in by_study[name].items():
            residuals[g].append(v)
    names = sorted(by_study)
    overlap = sorted(set.intersection(*(set(by_study[n]) for n in names))) if len(names) > 1 else []
    if len(overlap) >= 20:
        a, b = (np.array([by_study[n][g] for g in overlap]) for n in names[:2])
        noise = robust_variance((a - b) / math.sqrt(2))
        between = max(0., robust_variance((a + b) / 2) - noise / 2)
        shrink = {1: between / (between + noise) if between + noise else 0.,
                  2: between / (between + noise / 2) if between + noise / 2 else 0.}
    else:
        noise = between = None
        shrink = {1: .5, 2: .5}
    effects = {g: shrink[min(len(v), 2)] * float(np.clip(np.mean(v), -LOG_LIMIT, LOG_LIMIT))
               for g, v in residuals.items()}
    return effects, dict(overlap=len(overlap), noise_variance=noise,
                         between_variance=between, shrink_single=shrink[1],
                         shrink_double=shrink[2])


def fit_models(studies):
    blend = fit(studies, length=False)
    length = fit(studies, length=True)
    effects, pooling = gene_effects(studies, length)
    return {"blend": blend, "length": length}, effects, pooling


def predict(rows, method, models, effects):
    if method == "reference":
        return shares_with_model(rows, dict(beta=0., gamma=0., x_center=0.))
    if method == "rna":
        w = np.array([r["total_templates"] * r["aa"] for r in rows])
        return (w / w.sum()).tolist()
    return shares_with_model(rows, models["length" if method == "gene" else method],
                             effects if method == "gene" else None)


def scores(pred, obs):
    p, y = np.asarray(pred), np.asarray(obs)
    if len(p) < 2 or np.any(p <= 0) or np.any(y <= 0):
        raise ValueError("Scores require positive common support")
    e = np.log2(p / y)
    e -= np.median(e)
    rho = (float(spearmanr(p, y).statistic)
           if np.ptp(p) > 1e-12 * np.max(p) and np.ptp(y) > 1e-12 * np.max(y)
           else None)
    return dict(n=len(e), centered_median_abs_log2=float(np.median(np.abs(e))),
                centered_rmse_log2=float(np.sqrt(np.mean(e ** 2))),
                centered_p90_abs_log2=float(np.quantile(np.abs(e), .9)),
                spearman=rho)


def evaluation(studies):
    records = []
    for fold in range(5):
        training = {s: [(r, v) for r, v in pairs if r["family_fold"] != fold]
                    for s, pairs in studies.items()}
        models, effects, _ = fit_models(training)
        for study, pairs in studies.items():
            held = [(r, v) for r, v in pairs if r["family_fold"] == fold]
            rows, obs = zip(*held)
            for method in METHODS:
                records.append(dict(split="family", train="both", study=study, fold=fold,
                                    method=method, **scores(predict(rows, method, models, effects), obs)))
    for train, study in (("arango", "park"), ("park", "arango")):
        models, effects, _ = fit_models({train: studies[train]})
        rows, obs = zip(*studies[study])
        for method in METHODS:
            records.append(dict(split="study", train=train, study=study, fold=-1,
                                method=method, **scores(predict(rows, method, models, effects), obs)))
    return records


def verify():
    settings = json.loads((DEST / "settings.json").read_text())
    for name, sha in settings["frozen_sha256"].items():
        if digest(DEST / name) != sha:
            raise ValueError("Frozen footprint forecast changed: " + name)
    return settings


def freeze():
    if (DEST / "settings.json").exists():
        return verify()
    rows, studies, paths = inputs()
    models, effects, pooling = fit_models(studies)
    pred = {m: predict(rows, m, models, effects) for m in METHODS}
    forecasts = []
    for i, r in enumerate(rows):
        forecasts.append(dict(**r, **{m + "_share": float(pred[m][i]) for m in METHODS}))
    write(DEST / "forecasts.csv.gz", forecasts)
    write(DEST / "gene_effects.csv.gz", [dict(gene=g, effect_log=v) for g, v in sorted(effects.items())])
    write(OUTDIR / "development_scores.csv", evaluation(studies))
    cap, targets = [], []
    for method in METHODS:
        shares = pred[method]
        for active in (.25, .5, 1.):
            bounds = feasibility(rows, shares, active_fraction=active)
            cap.append(dict(method=method, active_fraction=active, feasible=bounds["feasible"],
                            minimum_total=bounds["minimum_total"], maximum_total=bounds["maximum_total"],
                            lower_binding_gene=bounds["lower_binding_gene"],
                            upper_binding_gene=bounds["upper_binding_gene"],
                            reference_total=bounds["reference_total"],
                            reference_violations=len(bounds["reference_violations"]),
                            unknown_capacity=len(bounds["missing_capacity_genes"])))
        ref_total = sum(log_features(r, 0)[0] for r in rows)
        for r, share in zip(rows, shares):
            if r["gene"] not in TARGETS:
                continue
            n = ref_total * share
            demand = r["synthesis_chains_h"] * r["aa"] / 3600
            capacity = .5 * r["total_templates"] * r["aa"] / 10
            targets.append(dict(method=method, gene=r["gene"], aa=r["aa"],
                                templates=r["total_templates"], synthesis_chains_h=r["synthesis_chains_h"],
                                predicted_share=share, conditional_ribosomes=n,
                                implied_aa_s=demand / n if n else None,
                                packing_fraction=n / capacity if capacity else None))
    write(OUTDIR / "feasibility.csv", cap)
    write(OUTDIR / "targets.csv", targets)
    settings = dict(
        models=models, pooling=pooling, methods=METHODS, default="length",
        default_note="Exploratory observation proxy only. No change to protein synthesis or ATP demand.",
        study_counts={s: len(v) for s, v in studies.items()},
        fit="Equal-study Huber log loss, delta ln(2), ridge 0.01 on beta and gamma. "
            "beta in [0,1], gamma in [-1.5,1.5]. Free study intercepts.",
        equations="n0=J_chains_per_h*aa/(3600*6); x=ln(M/J)-median_train; "
                  "z=ln(aa/300); expected RPF share ∝ n0 exp(beta*x+gamma*z+gene_effect). "
                  "RNA baseline ∝ M*aa, reference ∝ n0.",
        effects="Study-centered residuals. Shrink single/double observations using robust "
                "cross-study variance components; clip raw log residual to ±ln(4). "
                "Single-study fits use fixed 0.5 shrink.",
        scoring="Common positive mapped support per study; log2 errors median centered. "
                "Family folds hold named-family components across both studies. Study transfer "
                "fits all parameters and gene effects using only the source study.",
        feasibility="Conditional interpretation only: assume RPF shares equal physical occupancy, "
                    "3–12 aa/s, 10 aa spacing, active template fractions 0.25/0.5/1. "
                    "Intersection is over all supplied genes; reference total is J*aa/(3600*6). "
                    "No physical constraint is applied to observation weights.",
        reserved="Guo 2010 GSE21992 mock 32 h GSM546920 footprint and GSM546921 RNA. "
                 "Metadata only before forecast freeze. Await explicit release.",
        source_sha256={str(p.relative_to(FROZEN.parent)): digest(p) for p in paths},
        frozen_sha256={n: digest(DEST / n) for n in ("forecasts.csv.gz", "gene_effects.csv.gz")},
    )
    write_json(DEST / "settings.json", settings)
    return settings


def release():
    """Score Guo only after the stored forecasts have been frozen and released."""
    from scipy.special import xlogy

    settings = verify()
    forecasts = read(DEST / "forecasts.csv.gz")
    source = SOURCE / "guo_mock_counts.csv.gz"
    by_gene = defaultdict(list)
    for row in read(source):
        if row["gene"]:
            by_gene[row["gene"]].append(row)
    joined = []
    for r in forecasts:
        matches = by_gene.get(r["gene"], [])
        p = matches[0] if len(matches) == 1 else None
        length = int(p["cds_nt"]) if p else None
        rpf = float(p["rpf_count"]) if p else None
        rna = float(p["rna_count"]) if p else None
        status = ("missing_gene" if not matches else "ambiguous_gene" if len(matches) != 1
                  else "length_mismatch" if abs(length / 3 / float(r["aa"]) - 1) > .05
                  else "zero_rpf" if rpf == 0 else "zero_rna" if rna == 0 else "positive")
        joined.append(dict(gene=r["gene"], accession=r["accession"], aa=float(r["aa"]),
                           refseq=p["refseq"] if p else None, cds_nt=length,
                           rpf_count=rpf, rna_count=rna, status=status,
                           arango_status=next_status(r["gene"]),
                           **{m + "_share": float(r[m + "_share"]) for m in METHODS}))
    mapped = [r for r in joined if r["status"] in ("positive", "zero_rpf", "zero_rna")]
    positive = [r for r in mapped if r["rpf_count"] > 0 and r["rna_count"] > 0]
    if not positive:
        raise ValueError("No positive Guo common support")
    cohorts = {
        "all_positive": positive,
        "depth_60_each": [r for r in positive if min(r["rpf_count"], r["rna_count"]) >= 60],
        "lower_depth": [r for r in positive if min(r["rpf_count"], r["rna_count"]) < 60],
        "short_200aa": [r for r in positive if r["aa"] <= 200],
        "mid_201_500aa": [r for r in positive if 200 < r["aa"] <= 500],
        "long_gt500aa": [r for r in positive if r["aa"] > 500],
        "arango_eligible": [r for r in positive if r["arango_status"] == "eligible"],
        "arango_other": [r for r in positive if r["arango_status"] != "eligible"],
    }
    records = []
    for cohort, rows in cohorts.items():
        if len(rows) < 3:
            continue
        rpf = np.array([r["rpf_count"] for r in rows])
        rna = np.array([r["rna_count"] for r in rows])
        nt = np.array([r["cds_nt"] for r in rows])
        for method in (*METHODS, "guo_rna_conditional"):
            pred = rna.copy() if method == "guo_rna_conditional" else np.array(
                [r[method + "_share"] for r in rows])
            pred = pred / pred.sum()
            observed = rpf / rpf.sum()
            for endpoint, x, y in (
                ("rpf_count_share", pred, observed),
                ("rpf_rpkm", pred / nt, observed / nt),
                ("rpf_per_rna_proxy", pred / (rna / rna.sum()),
                 observed / (rna / rna.sum())),
            ):
                records.append(dict(cohort=cohort, method=method, endpoint=endpoint,
                                    **scores(x, y)))
    # Multinomial deviance on all mapped genes also retains observed zero counts.
    # This is a descriptive count score, not a goodness-of-fit p value.
    count_scores = []
    y = np.array([r["rpf_count"] for r in mapped])
    for method in METHODS:
        p = np.array([r[method + "_share"] for r in mapped])
        expected = y.sum() * p / p.sum()
        dev = 2 * np.sum(xlogy(y, y / expected))
        count_scores.append(dict(method=method, genes=len(y), reads=float(y.sum()),
                                 multinomial_deviance=float(dev),
                                 deviance_per_read=float(dev / y.sum())))
    write(OUTDIR / "guo_scores.csv", records)
    write(OUTDIR / "guo_count_scores.csv", count_scores)
    write(OUTDIR / "guo_genes.csv.gz", joined)
    write(OUTDIR / "guo_targets.csv", [r for r in joined if r["gene"] in TARGETS])
    write_json(OUTDIR / "guo_release.json", dict(
        forecast_sha256=settings["frozen_sha256"], source_sha256=digest(source),
        status_counts=dict(Counter(r["status"] for r in joined)),
        mapped_genes=len(mapped), positive_common_genes=len(positive),
        note="No Guo values were used for fitting or selecting a model. Scores use "
             "positive matched counts and median-centered log2 errors. The Guo RNA "
             "conditional baseline uses measured Guo RNA and is not a forecast. "
             "Count scores retain RPF zeros. One pooled library per assay gives no "
             "biological replicate variance. RPKM and RPF/RNA log errors share "
             "algebraic denominators with the count score and are not independent evidence.",
    ))
    return records


def next_status(gene):
    # Replaced by the frozen allocation annotation when joining at release.
    return _arango_status()[gene]


def _arango_status():
    global _STATUS
    if "_STATUS" not in globals():
        _STATUS = {r["gene"]: r["footprint_status"]
                   for r in read(FROZEN / "allocation/forecasts.csv.gz")}
    return _STATUS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "verify", "release"))
    args = parser.parse_args()
    if args.action == "release":
        rows = release()
        for r in rows:
            if r["cohort"] == "all_positive" and r["endpoint"] == "rpf_count_share":
                print(r["method"], r["n"], round(r["centered_median_abs_log2"], 3))
    else:
        print(json.dumps(freeze() if args.action == "freeze" else verify(), indent=2))


if __name__ == "__main__":
    main()
