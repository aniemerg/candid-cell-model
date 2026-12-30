"""Freeze HeLa transcript-count predictions for independent bDNA-smFISH.

The counts are a scenario from Nagaraj relative RNA abundances, not a
measurement of total transcripts. No target workbook is read by freeze.
"""
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "frozen/transcripts/stocks.csv.gz"
DATA = ROOT / "data/absolute_translation"
FROZEN = ROOT / "frozen/absolute_translation"
OUT = ROOT / "outputs/absolute_translation"
SCALES = {
    "model_580k": 580000,
    "borrowed_200k": 200000,
    "borrowed_330k": 330000,
    "capture_69752": 69752,
}


def read(path):
    with gzip.open(path, "rt", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
            with io.TextIOWrapper(z, newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)


def freeze():
    rows = []
    for r in read(SOURCE):
        fraction = float(r["fraction"])
        rows.append(dict(gene_symbol=r["gene_symbol"],
            ensembl_gene_id=r["source_ensembl_ids"].split(".")[0],
            fraction=fraction,
            **{name:fraction*count for name,count in SCALES.items()}))
    write(FROZEN / "forecast.csv.gz", rows)
    (FROZEN / "settings.json").write_text(json.dumps(dict(
        source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        n=len(rows), scales=SCALES,
        scale_sources={
            "model_580k":"Current Cell total mRNA assumption",
            "borrowed_200k":"Tauber et al. 2020 cites prior HeLa estimate (doi:10.1016/j.cell.2019.12.031)",
            "borrowed_330k":"Tauber et al. 2020 borrows U2OS estimate for HeLa",
            "capture_69752":"Walsh 2015 UCSD thesis, Table 3.3 adjusted 9-cell mean, related to doi:10.1039/c5lc00445d; capture bias unknown",
        },
        target="Battich et al. 2013 HeLa Kyoto bDNA-smFISH, Supplementary Table 3",
        target_doi="10.1038/nmeth.2657",
        comparison="Exact unique symbol or uniquely mapped Ensembl ID; arithmetic mean of two biological replicate spots/cell",
        metrics="Equal gene weight, positive in both replicates; Spearman, log2 MAE and RMSE. Report coverage and zeros separately. No pseudocount.",
        scale_diagnostic="Median log2 observed/predicted is descriptive only; no scale is fitted for primary scores.",
        exposure="Paper methods and aggregate study descriptions seen. No gene-level target table opened.",
    ), indent=2) + "\n")


def extract(path):
    """Extract reported spots, corrections and detection flags from Table 3."""
    from zipfile import ZipFile
    from xml.etree import ElementTree as ET
    import re
    ns = {"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with ZipFile(path) as z:
        strings = ["".join(x.itertext()) for x in
                   ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si",ns)]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    rows = []
    for row in sheet.findall(".//m:row",ns):
        cells = {}
        for cell in row.findall("m:c",ns):
            address = re.fullmatch(r"([A-Z]+)([0-9]+)",cell.get("r",""))
            if not address or int(address[2]) <= 12:
                continue
            value = cell.find("m:v",ns)
            value = value.text if value is not None else ""
            if cell.get("t") == "s" and value:
                value = strings[int(value)]
            cells[address[1]] = value
        if not cells.get("B"):
            continue
        rows.append(dict(gene_symbol=cells["B"], entrez_id=cells.get("C",""),
            spots_rep1=cells.get("D",""), spots_rep2=cells.get("E",""),
            fraction_above_rep1=cells.get("F",""), fraction_above_rep2=cells.get("G",""),
            corrected_spots_rep1=cells.get("H",""), corrected_spots_rep2=cells.get("I",""),
            replicates_above_background=cells.get("J","")))
    write(DATA / "battich_table3.csv.gz", rows)
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT / "release.json").write_text(json.dumps(dict(
        source_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        n_table_rows=len(rows)),indent=2)+"\n")
    score()


def score():
    from collections import Counter
    import numpy as np
    from scipy.stats import spearmanr
    source = read(FROZEN / "forecast.csv.gz")
    target = read(DATA / "battich_table3.csv.gz")
    sc = Counter(r["gene_symbol"].upper() for r in source)
    tc = Counter(r["gene_symbol"].upper() for r in target)
    predicted = {r["gene_symbol"].upper():r for r in source if sc[r["gene_symbol"].upper()]==1}
    def number(s):
        try:
            x = float(s)
            return x if math.isfinite(x) else None
        except (ValueError, TypeError):
            return None
    details = []
    status_counts = Counter()
    for r in target:
        gene = r["gene_symbol"].upper()
        p = predicted.get(gene)
        raw = [number(r["spots_rep1"]),number(r["spots_rep2"])]
        corrected = [number(r["corrected_spots_rep1"]),number(r["corrected_spots_rep2"])]
        status = ("ambiguous_target_symbol" if tc[gene] != 1 else
                  "ambiguous_source_symbol" if sc[gene] > 1 else
                  "no_source_symbol" if p is None else
                  "missing_raw" if any(x is None for x in raw) else
                  "nonpositive_raw" if any(x <= 0 for x in raw) else "matched_positive")
        status_counts[status] += 1
        details.append(dict(gene_symbol=gene, entrez_id=r["entrez_id"], status=status,
            ensembl_gene_id=p["ensembl_gene_id"] if p else "",
            spots_rep1=raw[0] if raw[0] is not None else "",
            spots_rep2=raw[1] if raw[1] is not None else "",
            corrected_spots_rep1=corrected[0] if corrected[0] is not None else "",
            corrected_spots_rep2=corrected[1] if corrected[1] is not None else "",
            replicates_above_background=r["replicates_above_background"],
            **{k:float(p[k]) if p else "" for k in SCALES}))
    metrics = []
    for endpoint in ("raw", "corrected"):
        for support in ("all_positive", "both_above_background"):
            matched = []
            for r in details:
                if r["status"] != "matched_positive":
                    continue
                if support == "both_above_background" and number(r["replicates_above_background"]) != 2:
                    continue
                a,b = ((r["spots_rep1"],r["spots_rep2"]) if endpoint == "raw" else
                       (r["corrected_spots_rep1"],r["corrected_spots_rep2"]))
                if a == "" or b == "" or a <= 0 or b <= 0:
                    continue
                matched.append((r, (a+b)/2))
            y = np.array([v for _,v in matched])
            for scale in SCALES:
                p = np.array([r[scale] for r,_ in matched])
                err = np.log2(p/y)
                metrics.append(dict(endpoint=endpoint, support=support, scale=scale, n=len(y),
                    log2_mae=float(np.abs(err).mean()), log2_rmse=float(np.sqrt(np.mean(err**2))),
                    spearman=float(spearmanr(p,y).statistic),
                    median_observed_over_predicted=float(2**(-np.median(err)))))
    write(OUT / "matched.csv.gz",details)
    (OUT / "scores.json").write_text(json.dumps(dict(
        status_counts=dict(status_counts), scores=metrics,
        comparison="Uppercase unique exact symbols; equal gene weights; arithmetic mean of two replicate counts",
        primary="raw / all_positive; corrected and above-background subsets are diagnostics",
        caution="Observed spots/cell are predominantly cytoplasmic; detection, probe specificity and cell-cycle selection affect absolute comparison."
    ),indent=2)+"\n")


def context_diagnostics():
    """Describe assay replicate spread and target-gene coverage after release."""
    import numpy as np
    target = read(DATA / "battich_table3.csv.gz")
    scores = read(OUT / "matched.csv.gz")
    ratios = []
    for r in scores:
        if r["status"] == "matched_positive":
            a,b = float(r["spots_rep1"]),float(r["spots_rep2"])
            ratios.append(abs(math.log2(a/b)))
    aliases = {"QTRT1":(), "QTRT2":("QTRTD1",), "QNG1":("C9ORF64",),
               "QTMAN":("GTDC1",), "QTGAL":("B3GNTL1",), "SLC35F2":(),
               "SLC2A1":(), "LDHA":(), "PFKP":(), "HK1":(), "HK2":(),
               "PKM":(), "ACTB":(), "ALDH2":()}
    forecast = {r["gene_symbol"].upper():r for r in read(FROZEN / "forecast.csv.gz")}
    by_gene = {r["gene_symbol"].upper():r for r in target}
    focal = []
    for gene, names in aliases.items():
        choices = (gene,*names)
        f = next((forecast[n] for n in choices if n in forecast),None)
        t = next((by_gene[n] for n in choices if n in by_gene),None)
        focal.append(dict(model_gene=gene,
            forecast_symbol=f["gene_symbol"] if f else "",
            predicted_580k=float(f["model_580k"]) if f else "",
            target_symbol=t["gene_symbol"] if t else "",
            target_spots_rep1=t["spots_rep1"] if t else "",
            target_spots_rep2=t["spots_rep2"] if t else "",
            target_corrected_rep1=t["corrected_spots_rep1"] if t else "",
            target_corrected_rep2=t["corrected_spots_rep2"] if t else "",
            above_background=t["replicates_above_background"] if t else ""))
    with (OUT / "focal.csv").open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(focal[0]))
        w.writeheader()
        w.writerows(focal)
    (OUT / "replicate_spread.json").write_text(json.dumps(dict(
        n=len(ratios), median_abs_log2_ratio=float(np.median(ratios)),
        p90_abs_log2_ratio=float(np.quantile(ratios,.9)),
        note="Between-replicate mean spot counts, not within-cell CV or a standard error."
    ),indent=2)+"\n")


def crossfit():
    """Post-release family-held-out calibration using RNA and length features."""
    import hashlib
    import re
    from collections import defaultdict
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix, eye, hstack, vstack
    from scipy.stats import spearmanr

    def unique(rows, key):
        d = defaultdict(list)
        for r in rows:
            k = key(r)
            if k:
                d[k].append(r)
        return {k:v[0] for k,v in d.items() if len(v)==1}
    def fold(g):
        family = re.sub(r"[0-9]+[A-Z]*$", "",g) or g
        return int(hashlib.sha256(family.encode()).hexdigest()[:12],16)%5
    source = unique(read(FROZEN / "forecast.csv.gz"),lambda r:r["gene_symbol"].upper())
    encode = unique(read(ROOT / "data/mrna/encode_hela_s3_gene_tpm.csv.gz"),
                    lambda r:r["gene_id"].split(".")[0])
    # Gene symbols with multiple protein records or grouped paralogs are
    # excluded from the length feature. Only sequence length is used.
    protein = unique(read(ROOT / "frozen/abundance/copies.csv.gz"),
                     lambda r:r["gene"].upper() if ";" not in r["gene"] else "")
    measured = {r["gene_symbol"]:r for r in read(OUT / "matched.csv.gz")
                if r["status"]=="matched_positive"}
    genes = sorted(source)
    n = len(genes)
    x = np.empty(n)
    design = np.zeros((n,7))
    folds = np.empty(n,dtype=int)
    features = []
    for i,g in enumerate(genes):
        s = source[g]
        x[i] = math.log2(float(s["model_580k"]))
        e = encode.get(s["ensembl_gene_id"])
        et = (float(e["tpm_rep1"])+float(e["tpm_rep2"]))/2 if e else None
        estatus = "missing" if et is None else "zero" if et<=0 else "positive"
        aa = float(protein[g]["aa"]) if g in protein else None
        if aa is not None and aa<=0:
            aa = None
        delta = math.log2(580000*et/1e6)-x[i] if estatus=="positive" else 0.
        design[i] = [1.,x[i]-4,delta,float(estatus=="zero"),float(estatus=="missing"),
                     math.log2(aa/400) if aa else 0.,float(aa is None)]
        folds[i] = fold(g)
        features.append(dict(gene_symbol=g,ensembl_gene_id=s["ensembl_gene_id"],
            fold=int(folds[i]), encode_status=estatus, encode_tpm=et if et is not None else "",
            protein_length_aa=aa if aa else ""))
    has_y = np.array([g in measured for g in genes])
    y = np.full(n,np.nan)
    for i in np.flatnonzero(has_y):
        r = measured[genes[i]]
        y[i] = math.log2((float(r["spots_rep1"])+float(r["spots_rep2"]))/2)

    bounds = [(-4.,4.),(-.5,.5),(0.,1.),(-2.,2.),(-2.,2.),(-.5,.5),(-2.,2.)]
    names = ["intercept","logN_centered_at_4","encode_log_delta",
             "encode_zero","encode_missing","log_length_over_400","length_missing"]
    variants = {"nagaraj":x.copy(),
                "midpoint":x+0.5*design[:,2]}
    coefficients = {}
    for method, columns in (("n_fit",2),("n_encode_fit",5),("n_encode_length_fit",7)):
        pred = np.empty(n)
        coefficients[method] = {}
        for f in range(5):
            train = has_y & (folds!=f)
            held = folds==f
            X = csr_matrix(design[train,:columns])
            count = X.shape[0]
            identity = eye(count,format="csr")
            A = vstack([hstack([X,-identity]),hstack([-X,-identity])],format="csr")
            residual = y[train]-x[train]
            fit = linprog(np.r_[np.zeros(columns),np.ones(count)],
                          A_ub=A,b_ub=np.r_[residual,-residual],
                          bounds=bounds[:columns]+[(0,None)]*count,method="highs")
            if not fit.success:
                raise RuntimeError(f"Median regression failed for {method}, fold {f}: {fit.message}")
            pred[held] = x[held]+design[held,:columns] @ fit.x[:columns]
            coefficients[method][str(f)] = dict(zip(names[:columns],map(float,fit.x[:columns]),strict=True))
        variants[method] = pred
    rows = []
    for i,g in enumerate(genes):
        rows.append(dict(**features[i], target_available=int(has_y[i]),
            **{method:float(2**pred[i]) for method,pred in variants.items()}))
    write(OUT / "crossfit_forecasts.csv.gz",rows)
    masks = {
        "all_positive":has_y,
        "encode_positive":has_y & np.array([r["encode_status"]=="positive" for r in features]),
        "encode_zero":has_y & np.array([r["encode_status"]=="zero" for r in features]),
        "encode_missing":has_y & np.array([r["encode_status"]=="missing" for r in features]),
        "length_available":has_y & np.array([r["protein_length_aa"]!="" for r in features]),
    }
    both = np.zeros(n,dtype=bool)
    for i in np.flatnonzero(has_y):
        both[i] = float(measured[genes[i]]["replicates_above_background"] or 0)==2
    masks["both_above_background"] = has_y & both
    metrics = []
    for support,mask in masks.items():
        for method,pred in variants.items():
            if not mask.any():
                continue
            error = pred[mask]-y[mask]
            metrics.append(dict(support=support,method=method,n=int(mask.sum()),
                median_abs_log2=float(np.median(np.abs(error))),
                mean_abs_log2=float(np.mean(np.abs(error))),
                rmse_log2=float(np.sqrt(np.mean(error**2))),
                spearman=float(spearmanr(pred[mask],y[mask]).statistic),
                median_observed_over_predicted=float(2**(-np.median(error)))))
    with (OUT / "crossfit_scores.csv").open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(metrics[0]))
        w.writeheader()
        w.writerows(metrics)
    (OUT / "crossfit_coefficients.json").write_text(json.dumps(dict(
        method="Five-fold symbol-stem split; bounded least-absolute-deviation regression on raw spot log2",
        features=names,coefficient_bounds=bounds,coefficients=coefficients,
        coverage={k:int(v.sum()) for k,v in masks.items()},
        total_source_genes=n,target_positive=int(has_y.sum()),
        target_table_rows=len(read(DATA / "battich_table3.csv.gz")),
        limitation="Post-release exploratory cross-fitting within one FISH study. Missing ENCODE and length use separate indicators. Protein sequence length is a feature only."
    ),indent=2)+"\n")
    target_rows = read(OUT / "matched.csv.gz")
    from collections import Counter
    coverage = Counter((r["status"],r["replicates_above_background"] or "missing")
                       for r in target_rows)
    (OUT / "target_coverage.json").write_text(json.dumps(
        [dict(match_status=k[0],replicates_above_background=k[1],genes=v)
         for k,v in sorted(coverage.items())],indent=2)+"\n")
    packing(genes,variants,features,has_y)


def packing(genes, variants, features, has_y):
    """Fixed translation demand under each OOF RNA scenario."""
    import numpy as np
    from runs.hela.expression import Program, ExpressionConfig
    from runs.hela.context import Context
    from runs.hela import metabolism as met
    cfg = ExpressionConfig()
    program = Program(Context(),cfg,extra=met.EXTRA,
                      active_overrides=(("MDH1",max(cfg.active_fraction,met.MDH1_MIN)),))
    pos = {g:i for i,g in enumerate(genes)}
    rows = []
    summary = {}
    for method,pred in variants.items():
        n_explicit = len(program.genes)
        changed = program.templates[:n_explicit].copy()
        for i,g in enumerate(program.genes):
            j = pos.get(g.upper())
            if j is not None:
                changed[i] = 2**pred[j]
        remaining = cfg.total_mrna*program.c.size_scale - changed.sum()
        old_remaining = program.templates[n_explicit:].sum()
        if remaining <= 0 or old_remaining <= 0:
            raise ValueError("Corrected explicit stocks leave no bulk RNA")
        stocks = np.r_[changed,program.templates[n_explicit:] * remaining/old_remaining]
        method_rows = []
        for i,g in enumerate(program.names):
            j = pos.get(g.upper())
            required = program.occupied[i]*cfg.spacing_aa/(stocks[i]*program.length[i])
            occupancy = required/program.active[i]
            method_rows.append(dict(method=method,gene=g,
                target_fish_positive=int(j is not None and has_y[j])
                    if j is not None else 0,
                encode_status=features[j]["encode_status"] if j is not None else "bulk",
                baseline_templates=program.templates[i],scenario_templates=stocks[i],
                current_active_fraction=program.active[i],required_active_fraction=required,
                minimum_templates_at_current_active=program.occupied[i]*cfg.spacing_aa/(program.active[i]*program.length[i]),
                occupancy_fraction_of_active_capacity=occupancy,
                feasible_at_current_fraction=int(occupancy<=1),
                feasible_if_all_active=int(required<=1)))
        rows.extend(method_rows)
        summary[method] = dict(
            infeasible_current=[r["gene"] for r in method_rows if not r["feasible_at_current_fraction"]],
            infeasible_all_active=[r["gene"] for r in method_rows if not r["feasible_if_all_active"]],
            bulk_template_multiplier=float(remaining/old_remaining))
    write(OUT / "packing.csv.gz",rows)
    (OUT / "packing_summary.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["freeze"]:
        freeze()
    elif len(args)==2 and args[0]=="release":
        extract(args[1])
    elif args == ["score"]:
        score()
    elif args == ["context"]:
        context_diagnostics()
    elif args == ["crossfit"]:
        crossfit()
    else:
        raise SystemExit("Usage: python -m calibration.hela.absolute_translation freeze | release FILE | score | context | crossfit")
