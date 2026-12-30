"""Study-level transfer of whole-cell HeLa chain estimates.

The development command never reads the reserved file. The release command
scores the previously exported forecast and does not fit any model.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from runs.hela.abundance import (
    METHODS, PROTEIN_PG, IDENTIFIED_FRACTION, estimate, pg,
)
from .measures import ROOT, DATA, FROZEN, OUT, digest, fold, read, write, write_json
from .tools.stock_index import candidates

SOURCES = DATA / "abundance"
DEV = ("NA11", "WI12", "KU14", "HE15", "IT16")
HELD = ("BJ17", "MO21")
FOCUS = {"Q9BXR0": "QTRT1", "Q9H974": "QTRT2", "Q5T6V5": "QNG1",
         "Q4AE62": "QTMAN", "Q67FW5": "QTGAL", "Q8IXU6": "SLC35F2",
         "P11166": "SLC2A1", "P52789": "HK2", "Q01813": "PFKP",
         "P00338": "LDHA", "P14618": "PKM", "P19367": "HK1",
         "P04406": "GAPDH", "P06733": "ENO1", "P04075": "ALDOA",
         "P00558": "PGK1", "P00390": "GSR", "P06703": "S100A6"}
MIN_STUDIES = 2


def matrix(rows, names):
    return np.array([[float(row[name]) if row.get(name) else np.nan for name in names] for row in rows])


def score(study, observed, forecasts, counts, mapped, measured, phase):
    positive = np.isfinite(observed) & (observed > 0)
    rows = []
    for cohort, mask in (("all", np.ones_like(mapped)), ("SC03", mapped)):
        eligible = positive & (counts >= MIN_STUDIES) & mask
        for name, predicted in forecasts.items():
            p, y = predicted[eligible], observed[eligible]
            rows.append(dict(stage=phase, study=study, cohort=cohort, method=name,
                             measured_study=measured, **fold(p, y)))
    return rows


def comparison(scores):
    """One vote per study. Select on composition, judging absolute scale separately."""
    by_method = defaultdict(list)
    for s in scores:
        if s["cohort"] == "all":
            by_method[s["method"]].append(s)
    keys = ("median_abs_log2", "median_fold", "within_2x", "centered_median_abs_log2",
            "centered_within_2x", "spearman")
    out = []
    for method, rows in by_method.items():
        means = {k: float(np.mean([r[k] for r in rows])) if rows[0][k] is not None else None for k in keys}
        out.append(dict(method=method, studies=len(rows), **means))
    return out


def development(frozen=FROZEN, output=OUT):
    dev_path = SOURCES / "development.csv.gz"
    rows = read(dev_path)
    acc = [r["accession"] for r in rows]
    if len(set(acc)) != len(acc):
        raise ValueError("Resolve duplicate UniProt IDs")
    index = candidates()
    mapped = np.array([len(index.get(a, ())) == 1 for a in acc])
    x = matrix(rows, DEV)
    mass = np.array([float(r["mass_Da"]) for r in rows])
    scores = []
    radius = defaultdict(list)
    for i, study in enumerate(DEV):
        train, observed = np.delete(x, i, axis=1), x[:, i]
        estimates = estimate(train, mass)
        eligible = np.isfinite(observed) & (estimates.detections >= MIN_STUDIES)
        for name, prediction in estimates.methods.items():
            errors = np.abs(np.log2(prediction[eligible] / observed[eligible]))
            radius[name].append(np.quantile(errors, (.5, .8, .9)))
        scores += score(study, observed, estimates.methods, estimates.detections, mapped,
                        int(np.sum(np.isfinite(observed))), "leave_study_out")
    summary = comparison(scores)
    # A physical initialization needs a common mass budget. Compare other
    # methods too, but deny an unconstrained total the role of size prior.
    selected = min((r for r in summary if r["method"] in METHODS[2:]),
                   key=lambda r: r["centered_median_abs_log2"])["method"]
    # Descriptive transfer bands. Equal weight per study, no Gaussian assumption.
    bands = dict(zip(("50", "80", "90"), map(float, np.mean(radius[selected], axis=0))))
    model = estimate(x, mass)
    y = model.methods[selected]
    records = []
    for i, r in enumerate(rows):
        a = acc[i]
        hit = index[a][0] if mapped[i] else None
        name = FOCUS.get(a, hit[0] if hit else r["gene"])
        stock = ".".join(hit[1:3][::-1]) if hit else ""
        records.append(dict(accession=a, gene=name, gene_in_S3=r["gene"], row=r["row"],
                            mass_Da=r["mass_Da"], aa=r["aa"], studies=int(model.detections[i]),
                            sc03_hits=len(index.get(a, ())), stock_expr=stock,
                            declaration=(f"{hit[3]}.py#{hit[4]}" if hit else ""),
                            start_expr=hit[5] if hit else "",
                            **{k: float(v[i]) for k, v in model.methods.items()},
                            input_copies=y[i], study_min=model.low[i], study_max=model.high[i]))
    dest = frozen / "abundance"
    out = output / "abundance"
    write(out / "leave_study_out.csv", scores)
    write(out / "development_means.csv", summary)
    write(dest / "copies.csv.gz", records)
    write(dest / "focus.csv", (r for r in records if r["accession"] in FOCUS))
    write(out / "mapped.csv.gz", (r for r in records if r["sc03_hits"] == 1))
    resolved = model.detections >= MIN_STUDIES
    info = dict(development=DEV, transfer=HELD, quantities="chains per cell", selected=selected,
                criterion="minimum equal-study mean of median absolute centered log2 errors among mass-budgeted models",
                development_mean_abs_log2_quantiles=bands,
                min_studies=MIN_STUDIES, detected=len(rows), detected_twice=int(sum(resolved)),
                mapped_once=int(sum(mapped)), mapped_and_detected_twice=int(sum(mapped & resolved)),
                detected_mass_pg=dict(zip(DEV, map(float, model.study_pg))),
                total_pg=PROTEIN_PG, assigned_fraction=IDENTIFIED_FRACTION,
                used_pg=float(pg(y, mass)), mapped_pg=float(pg(y[mapped], mass[mapped])),
                sha256_development=digest(dev_path), sha256_forecast=digest(dest / "copies.csv.gz"),
                source_sha256={p: digest(ROOT / p) for p in
                               ("runs/hela/abundance.py", "calibration/hela/tools/stock_index.py",
                                "data/human_proteins.tsv")})
    write_json(dest / "settings.json", info)
    print(selected, info["detected_twice"], "eligible,", info["mapped_and_detected_twice"], "mapped")
    return info


def release(frozen=FROZEN, output=OUT):
    forecast = frozen / "abundance"
    out = output / "abundance"
    lock = json.loads((forecast / "settings.json").read_text())
    if digest(forecast / "copies.csv.gz") != lock["sha256_forecast"]:
        raise ValueError("Use the original forecast")
    raw = read(SOURCES / "reserved.csv.gz")
    observed = {r["accession"]: r for r in raw}
    rows = read(forecast / "copies.csv.gz")
    acc = [r["accession"] for r in rows]
    y = matrix([observed.get(a, {}) for a in acc], HELD)
    methods = {name: np.array([float(r[name]) for r in rows]) for name in METHODS}
    counts = np.array([int(r["studies"]) for r in rows])
    mapped = np.array([int(r["sc03_hits"]) == 1 for r in rows])
    scores, per_protein, coverage = [], [], []
    for i, study in enumerate(HELD):
        actual = y[:, i]
        measured = sum(bool(r[study]) for r in raw)
        scores += score(study, actual, methods, counts, mapped, measured, "transfer")
        pred = methods[lock["selected"]]
        for cohort, subset in (("all", np.ones_like(mapped)), ("SC03", mapped)):
            ok = subset & np.isfinite(actual) & (actual > 0) & (counts >= MIN_STUDIES)
            errors = np.abs(np.log2(pred[ok] / actual[ok]))
            for q, width in lock["development_mean_abs_log2_quantiles"].items():
                coverage.append(dict(cohort=cohort, study=study, dev_percentile=q,
                                     width_fold=2**width, n=len(errors), fraction=np.mean(errors <= width)))
        for j, a in enumerate(acc):
            pred = methods[lock["selected"]][j]
            obs = actual[j]
            if not np.isfinite(obs) and a not in FOCUS:
                continue
            ok = bool(np.isfinite(obs) and obs > 0)
            status = ("unobserved" if not ok else "single_development_detection"
                      if counts[j] < MIN_STUDIES else "scored")
            per_protein.append(dict(study=study, accession=a, gene=rows[j]["gene"],
                                    stock_expr=rows[j]["stock_expr"], status=status,
                                    predicted=pred, observed=obs if ok else None,
                                    log2_error=np.log2(pred/obs) if ok else None))
    write(out / "transfer.csv", scores)
    write(out / "transfer_range.csv", coverage)
    write(out / "transfer_means.csv", comparison(scores))
    write(out / "transfer_proteins.csv.gz", per_protein)
    write(out / "transfer_focus.csv", (r for r in per_protein if r["accession"] in FOCUS))
    for row in scores:
        if row["method"] == lock["selected"]:
            print(row["study"], row["cohort"], row["n"], f'{row["median_fold"]:.3f}×')


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("phase", choices=("development", "release"))
    cli.add_argument("--frozen", type=Path, default=FROZEN)
    cli.add_argument("--out", type=Path, default=OUT)
    args = cli.parse_args()
    {"development": development, "release": release}[args.phase](args.frozen, args.out)
