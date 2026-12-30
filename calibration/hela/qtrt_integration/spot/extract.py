"""Extract SPOT protein fits and N/P ratios and score frozen QTRT forecasts."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, median

import openpyxl

TARGETS = {"Q9BXR0": "QTRT1", "Q9H974": "QTRT2"}
NAMES = {"QTRT1": "QTRT1", "QTRT2": "QTRT2", "QTRTD1": "QTRT2"}
TIMES = (6, 24, 40)
DOUBLINGS = (20, 24.67, 30)
SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC8748498.1/41467_2021_27639_MOESM4_ESM.xlsx"


def split(value):
    return tuple(t.strip() for t in str(value or "").split(";") if t.strip())


def bases(value):
    return {t.split("-")[0] for t in split(value)}


def finite(value):
    try:
        v = float(value)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def put(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def target_identity(accessions, names):
    acc = bases(accessions)
    genes = {NAMES.get(n, "?") for n in split(names)}
    if len(acc) != 1 or not acc <= TARGETS.keys():
        return ""
    gene = TARGETS[next(iter(acc))]
    return gene if not genes or genes == {gene} else ""


def krab(values):
    a, b, k, r = values
    return (all(v is not None for v in values) and 0.7 <= a <= 1.4
            and -0.15 <= b <= 0.25 and 0 <= k <= 5 and r >= 0.7)


def extract(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    identities = defaultdict(set)
    records = defaultdict(lambda: defaultdict(set))
    for sheet, ids, names, groups in (("pSILAC", 1, 2, 4), ("pSILAC-TMT", 5, 6, 8)):
        rows = wb[sheet].values
        next(rows)
        h = next(rows)
        if sheet == "pSILAC":
            assert h[ids] == "UniProt IDs" and h[groups] == "Protein group IDs"
            assert h[21:24] == ("6h_R1_N/P", "6h_R2_N/P", "6h_R3_N/P")
        else:
            assert h[ids] == "UniProt IDs" and h[groups] == "Protein group IDs"
            assert h[30:34] == ("comb.A", "comb.B", "comb.K", "comb.Rsq")
        for row in rows:
            acc, name, group = str(row[ids] or ""), str(row[names] or ""), str(row[groups] or "")
            group_ids = split(group)
            for gid in group_ids:
                identities[(sheet, gid)].add((acc, name))
            if not (bases(acc) & TARGETS.keys() or any(n in NAMES for n in split(name))):
                continue
            if sheet == "pSILAC":
                for time in TIMES:
                    for rep in range(1, 5):
                        idx = 21 + TIMES.index(time) * 4 + rep - 1
                        key = (sheet, group, f"R{rep}", str(time))
                        records[key][(acc, name)].add((finite(row[idx]),))
            else:
                key = (sheet, group, str(row[2] or ""), str(row[4] or ""))
                records[key][(acc, name)].add(tuple(finite(v) for v in row[30:34]) + (str(row[3] or ""),))
    wb.close()
    return identities, records


def resolve(sheet, group, identities):
    gids = split(group)
    if len(gids) != 1:
        return "", "multiple_group_ids"
    pairs = identities[(sheet, gids[0])]
    genes = {target_identity(a, n) for a, n in pairs}
    if len(genes) != 1 or "" in genes:
        return "", "ambiguous_identity"
    return next(iter(genes)), "unique"


def prepare(identities, records):
    fits, ratios = [], []
    for (sheet, group, rep, kind), pairs in sorted(records.items()):
        gene, status = resolve(sheet, group, identities)
        values = set().union(*pairs.values())
        acc = "|".join(sorted({a for a, _ in pairs}))
        names = "|".join(sorted({n for _, n in pairs}))
        for value in sorted(values, key=str):
            if sheet == "pSILAC-TMT":
                a, b, k, rsq, label = value
                accepted = bool(gene and len(values) == 1 and k is not None and k > 0
                                and kind in ("Label loss", "Label incorporation")
                                and rep in ("R1", "R2", "R3", "R4"))
                fits.append(dict(gene=gene, group=group, accessions=acc, names=names,
                                 replicate=rep, turnover_type=kind, label_state=label,
                                 A=a, B=b, K_h_inv=k, Rsq=rsq,
                                 aggregate_KRAB=krab(value[:4]), mapping_status=status,
                                 conflict=len(values) != 1, eligible=accepted))
            else:
                (ratio,) = value
                accepted = bool(gene and len(values) == 1 and ratio is not None and ratio >= 0)
                ratios.append(dict(gene=gene, group=group, accessions=acc, names=names,
                                   replicate=rep, time_h=int(kind), new_preexisting_ratio=ratio,
                                   new_fraction=ratio / (1 + ratio) if accepted else None,
                                   mapping_status=status, conflict=len(values) != 1, eligible=accepted))
    return fits, ratios


def score(fits, ratios, forecasts):
    # Each culture contributes one median of the accepted loss/incorporation fits.
    by_gene_rep = defaultdict(list)
    for row in fits:
        if row["eligible"]:
            by_gene_rep[row["gene"], row["replicate"]].append(row["K_h_inv"])
    by_gene_time = defaultdict(lambda: defaultdict(set))
    for row in ratios:
        if row["eligible"]:
            by_gene_time[row["gene"], row["time_h"]][row["replicate"]].add(row["new_fraction"])
    observed_k, observed_f = {}, {}
    for gene in TARGETS.values():
        ks = [median(v) for (g, _), v in by_gene_rep.items() if g == gene]
        if len(ks) >= 2:
            observed_k[gene] = median(ks)
        for time in TIMES:
            vals = [next(iter(v)) for v in by_gene_time[gene, time].values() if len(v) == 1]
            if len(vals) >= 2:
                observed_f[gene, time] = mean(vals)
    exponent, fractions, summaries, coverage = [], [], [], []
    for gene in TARGETS.values():
        nrep = sum(g == gene for g, _ in by_gene_rep)
        coverage.append(dict(gene=gene, accepted_fit_cultures=nrep,
                             exponent_status="covered" if gene in observed_k else "missing",
                             covered_fraction_times=sum((gene, t) in observed_f for t in TIMES),
                             **{f"ratio_cultures_{t}h": sum(len(v) == 1 for v in by_gene_time[gene, t].values())
                                for t in TIMES}))
    for doubling in DOUBLINGS:
        mu = math.log(2) / doubling
        for row in forecasts:
            gene, model = row["gene"], row["model"]
            rate = float(row["intrinsic_h_inv"]) + mu
            label = dict(gene=gene, model=model, doubling_h=doubling)
            if gene in observed_k:
                obs = observed_k[gene]
                err = math.log2(rate / obs)
                exponent.append(dict(**label, predicted_K_h_inv=rate, observed_K_h_inv=obs,
                                     log2_error=err, abs_log2_error=abs(err)))
            for t in TIMES:
                if (gene, t) in observed_f:
                    pred = -math.expm1(-rate * t)
                    obs = observed_f[gene, t]
                    fractions.append(dict(**label, time_h=t, predicted_new=pred, observed_new=obs,
                                          error=pred - obs, abs_error=abs(pred - obs)))
    for doubling in DOUBLINGS:
        for model in sorted({r["model"] for r in forecasts}):
            ks = [r for r in exponent if r["doubling_h"] == doubling and r["model"] == model]
            fs = [r for r in fractions if r["doubling_h"] == doubling and r["model"] == model]
            gene_errors = []
            for gene in TARGETS.values():
                vals = [r["abs_error"] for r in fs if r["gene"] == gene]
                if len(vals) >= 2:
                    gene_errors.append(mean(vals))
            summaries.append(dict(doubling_h=doubling, model=model, exponent_genes=len(ks),
                                  mean_abs_log2=mean(r["abs_log2_error"] for r in ks) if ks else None,
                                  fraction_genes=len(gene_errors),
                                  mean_abs_fraction_error=mean(gene_errors) if gene_errors else None))
    return fits, ratios, coverage, exponent, fractions, summaries


def aggregates(fits, ratios):
    cultures, timepoints = [], []
    for gene in TARGETS.values():
        for rep in ("R1", "R2", "R3", "R4"):
            values = [r["K_h_inv"] for r in fits if r["eligible"]
                      and r["gene"] == gene and r["replicate"] == rep]
            cultures.append(dict(gene=gene, replicate=rep, accepted_types=len(values),
                                 median_K_h_inv=median(values) if values else None))
        for time in TIMES:
            by_rep = defaultdict(set)
            for r in ratios:
                if r["eligible"] and r["gene"] == gene and r["time_h"] == time:
                    by_rep[r["replicate"]].add(r["new_fraction"])
            values = [next(iter(v)) for v in by_rep.values() if len(v) == 1]
            timepoints.append(dict(gene=gene, time_h=time, accepted_cultures=len(values),
                                   mean_new_fraction=mean(values) if len(values) >= 2 else None))
    return cultures, timepoints


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    identities, records = extract(args.workbook)
    fits, ratios = prepare(identities, records)
    with (Path(__file__).resolve().parent.parent / "frozen/protein.csv").open(newline="") as f:
        forecasts = list(csv.DictReader(f))
    fits, ratios, coverage, exponent, fractions, summary = score(fits, ratios, forecasts)
    args.output.mkdir(parents=True, exist_ok=False)
    cultures, timepoints = aggregates(fits, ratios)
    tables = {
        "fits": fits, "ratios": ratios, "fit_cultures": cultures, "fraction_times": timepoints,
        "coverage": coverage, "exponent_scores": exponent,
        "fraction_scores": fractions, "summary": summary,
    }
    for name, rows in tables.items():
        if rows:
            put(args.output / (name + ".csv"), list(rows[0]), rows)
    (args.output / "source.json").write_text(json.dumps(dict(
        source=SOURCE, doi="10.1038/s41467-021-27639-0",
        sha256=hashlib.sha256(args.workbook.read_bytes()).hexdigest(),
        sheets=["pSILAC", "pSILAC-TMT"],
        note="Protein columns only. Aggregation interpretation documented in README.",
    ), indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
