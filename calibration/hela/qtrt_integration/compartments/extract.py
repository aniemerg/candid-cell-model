"""Extract and score the frozen HeLa compartment comparisons from local workbooks."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import mean, median
import zipfile

import openpyxl

GENES = ("QTRT1", "QTRT2")
SYMBOLS = {"QTRT1": "QTRT1", "QTRT2": "QTRT2", "QTRTD1": "QTRT2"}
PHASES = {"G1": "G1", "Mitosis": "Mitosis",
          "Unsynchronized HeLa-S3 cells (M": "Unsynchronized"}
SPATIAL_PHASES = ("G1", "G1/S", "G2/M")
SPATIAL_COLS = ("G1_lambda", "G1S_lambda", "G2M_lambda")
FROZEN = Path(__file__).resolve().parent.parent / "frozen"


def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def symbol(value):
    return SYMBOLS.get(str(value or "").strip(), "")


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fields=None):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields or list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def halfpipe(path):
    with zipfile.ZipFile(path) as archive:
        data = archive.read("Supplementary_Table_Revision.xlsx")
    book = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
    selected, coverage = [], []
    for sheet, phase in PHASES.items():
        rows = book[sheet].values
        h = next(rows)
        assert h[:4] == ("3’UTR ID", "Gene Name", "Nuclear RNA Half-Life [min]",
                         "Cytosolic RNA Half-Life [min]")
        assert "Reliability Nuclear RNA Half-Life" in h[4]
        assert "Reliability Nuclear and Cytosolic" in h[5]
        data_rows = [(i, r) for i, r in enumerate(rows, 2) if any(v is not None for v in r)]
        ids = Counter(str(r[0] or "") for _, r in data_rows)
        matched = [(i, r) for i, r in data_rows if symbol(r[1])]
        for rownum, r in matched:
            uid = str(r[0] or "")
            nuclear, cytosolic = number(r[2]), number(r[3])
            unique = bool(uid) and ids[uid] == 1
            nuclear_ok = unique and number(r[4]) == 1 and nuclear is not None and nuclear > 0
            cytosolic_ok = unique and number(r[5]) == 1 and cytosolic is not None and cytosolic > 0
            selected.append(dict(phase=phase, row=rownum, gene=symbol(r[1]), symbol=r[1],
                                 utr_id=uid, id_rows_in_phase=ids[uid],
                                 nuclear_half_min=nuclear, cytosolic_half_min=cytosolic,
                                 nuclear_reliable=number(r[4]), joint_reliable=number(r[5]),
                                 nuclear_eligible=bool(nuclear_ok), cytosolic_eligible=bool(cytosolic_ok)))
        for gene in GENES:
            target = [r for r in selected if r["phase"] == phase and r["gene"] == gene]
            coverage.append(dict(phase=phase, gene=gene, phase_rows=len(data_rows),
                                 phase_unique_utr_ids=len(set(ids) - {""}),
                                 target_rows=len(target),
                                 target_unique_utr_ids=len({r["utr_id"] for r in target if r["utr_id"]}),
                                 nuclear_eligible=sum(r["nuclear_eligible"] for r in target),
                                 cytosolic_eligible=sum(r["cytosolic_eligible"] for r in target)))
    book.close()
    return selected, coverage, digest(data)


def spatial(path):
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = book["Supplementary Table 1"].values
    next(rows)
    assert next(rows)[0] == "Gene"
    panel = [(i, r[0]) for i, r in enumerate(rows, 3) if r[0] is not None]
    panel_counts = Counter(symbol(g) for _, g in panel if symbol(g))
    rows = book["Supplementary Table 2"].values
    next(rows)
    h = next(rows)
    assert h[0] == "gene"
    cols = [h.index(c) for c in SPATIAL_COLS]
    data = [(i, r) for i, r in enumerate(rows, 3) if r[0] is not None]
    counts = Counter(symbol(r[0]) for _, r in data if symbol(r[0]))
    selected, coverage = [], []
    for i, row in data:
        gene = symbol(row[0])
        if not gene:
            continue
        for phase, col in zip(SPATIAL_PHASES, cols):
            value = number(row[col])
            eligible = counts[gene] == 1 and value is not None
            selected.append(dict(gene=gene, symbol=row[0], row=i, phase=phase,
                                 lambda_per_h=value, table2_gene_rows=counts[gene],
                                 table1_gene_rows=panel_counts[gene], eligible=eligible))
    for gene in GENES:
        for phase in SPATIAL_PHASES:
            target = [r for r in selected if r["gene"] == gene and r["phase"] == phase]
            coverage.append(dict(gene=gene, phase=phase, table1_rows=len(panel),
                                 table2_rows=len(data), panel_matches=panel_counts[gene],
                                 estimate_rows=len(target), eligible=sum(r["eligible"] for r in target)))
    book.close()
    return selected, coverage


def compare(half, space):
    nuclear = read_csv(FROZEN / "nuclear.csv")
    slopes = read_csv(FROZEN / "spatial.csv")
    results = []
    for phase in PHASES.values():
        for compartment, boundary in (("nuclear", "mature"), ("nuclear", "precursor"),
                                      ("cytosolic", "once")):
            for gene in GENES:
                flag = compartment + "_eligible"
                value = compartment + "_half_min"
                vals = [r[value] for r in half if r["phase"] == phase
                        and r["gene"] == gene and r[flag]]
                pred = next(r for r in nuclear if r["gene"] == gene and
                            r["first_counted_state"] == ("mature" if boundary == "once" else boundary))
                prediction = float(pred[compartment + ("_replacement_half_min" if compartment == "nuclear"
                                                       else "_apparent_half_min")])
                observed = median(vals) if vals else None
                err = math.log2(prediction / observed) if observed is not None else None
                results.append(dict(study="Halfpipe", phase=phase, compartment=compartment,
                                    boundary=boundary, gene=gene, eligible_n=len(vals),
                                    prediction=prediction, observation=observed,
                                    signed_error=err, absolute_error=abs(err) if err is not None else None,
                                    error_unit="log2_ratio"))
    for phase in SPATIAL_PHASES:
        for boundary in ("precursor", "mature", "elongating"):
            for gene in GENES:
                vals = [r["lambda_per_h"] for r in space if r["gene"] == gene
                        and r["phase"] == phase and r["eligible"]]
                pred = next(r for r in slopes if r["gene"] == gene
                            and r["first_counted_state"] == boundary)
                prediction = float(pred["forecast_lambda_per_h"])
                observed = vals[0] if len(vals) == 1 else None
                err = prediction - observed if observed is not None else None
                results.append(dict(study="TEMPOmap", phase=phase, compartment="nuclear_fraction_slope",
                                    boundary=boundary, gene=gene, eligible_n=len(vals),
                                    prediction=prediction, observation=observed,
                                    signed_error=err, absolute_error=abs(err) if err is not None else None,
                                    error_unit="fraction_per_h"))
    return results


def summarize(rows):
    groups = {}
    for r in rows:
        key = tuple(r[k] for k in ("study", "phase", "compartment", "boundary", "error_unit"))
        groups.setdefault(key, []).append(r["absolute_error"])
    out = []
    for (study, phase, compartment, boundary, unit), errors in groups.items():
        covered = [e for e in errors if e is not None]
        out.append(dict(study=study, phase=phase, compartment=compartment, boundary=boundary,
                        error_unit=unit, covered_genes=len(covered), target_genes=len(errors),
                        mean_absolute_error=mean(covered) if covered else None))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("halfpipe_zip", type=Path)
    p.add_argument("tempomap_xlsx", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    half, hc, inner_hash = halfpipe(a.halfpipe_zip)
    space, sc = spatial(a.tempomap_xlsx)
    scores = compare(half, space)
    a.output.mkdir(parents=True, exist_ok=False)
    for name, rows in (("halfpipe_rows", half), ("halfpipe_coverage", hc),
                       ("spatial_rows", space), ("spatial_coverage", sc),
                       ("scores", scores), ("summary", summarize(scores))):
        if name == "spatial_rows":
            write_csv(a.output / (name + ".csv"), rows, [
                "gene", "symbol", "row", "phase", "lambda_per_h",
                "table2_gene_rows", "table1_gene_rows", "eligible"])
        elif rows:
            write_csv(a.output / (name + ".csv"), rows)
    provenance = dict(
        halfpipe_url="https://pmc-oa-opendata.s3.amazonaws.com/PMC11833738.1/lqaf006_supplemental_files.zip",
        halfpipe_sha256=digest(a.halfpipe_zip.read_bytes()),
        halfpipe_workbook_sha256=inner_hash,
        tempomap_url="https://pmc-oa-opendata.s3.amazonaws.com/PMC10172111.1/41592_2023_1829_MOESM3_ESM.xlsx",
        tempomap_sha256=digest(a.tempomap_xlsx.read_bytes()),
        nuclear_forecast_sha256=digest((FROZEN / "nuclear.csv").read_bytes()),
        spatial_forecast_sha256=digest((FROZEN / "spatial.csv").read_bytes()),
        frozen_rules="frozen/compartments.md",
    )
    (a.output / "sources.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
