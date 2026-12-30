"""Extract the frozen QTRT labeling comparison from the local Boisvert PRIDE archive.

The published group ratios have time labels only. Fraction-specific estimates
are conditional reconstructions from evidence rows. See ../frozen/labels.md
and ../frozen/labels-schema.md for the prospective rules.
"""

import argparse
import csv
import hashlib
import io
import math
import re
import statistics
import zipfile
from collections import Counter, defaultdict
from pathlib import Path


SHA256 = "b5c215952b033d1d238d18ebb8c24984b240550f54e66208f6097542c45cc3ff"
TIMES = (0.5, 4, 7, 11, 27, 48)
TARGETS = {"QTRT1": "Q9BXR0", "QTRT2": "Q9H974"}
ALIASES = {"QTRT1": {"QTRT1", "TGT", "TGUT"}, "QTRT2": {"QTRT2", "QTRTD1"}}
FRACTIONS = {"Cyto": "cytoplasm", "Nuc": "nucleus", "No": "nucleolus"}
SOURCE = "https://doi.org/10.1074/mcp.M111.011429"


def split(value):
    return {x.strip() for x in (value or "").split(";") if x.strip()}


def base_accession(value):
    return re.sub(r"-\d+$", "", value)


def positive(value):
    try:
        x = float(value)
    except (ValueError, TypeError):
        return None
    return x if math.isfinite(x) and x > 0 else None


def flagged(value):
    return (value or "").strip().lower() not in ("", "false", "0", "no")


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def rows(archive, member):
    with archive.open("Mq/" + member) as f:
        yield from csv.DictReader(
            io.TextIOWrapper(f, encoding="utf-8-sig", errors="replace"), delimiter="\t"
        )


def write_csv(path, fields, records):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def group_candidates(archive):
    candidates = []
    for r in rows(archive, "proteinGroups.txt"):
        genes = split(r["Gene Names"])
        accs = {base_accession(a) for a in split(r["Uniprot"])}
        hits = [g for g, a in TARGETS.items() if a in accs or genes & ALIASES[g]]
        for g in hits:
            reason = "accepted"
            if flagged(r.get("Reverse")) or flagged(r.get("Contaminant")):
                reason = "reverse_or_contaminant"
            elif flagged(r.get("Only identified by site")):
                reason = "site_only"
            elif accs != {TARGETS[g]}:
                reason = "conflicting_or_missing_base_accessions"
            elif not genes or not genes <= ALIASES[g]:
                reason = "conflicting_or_missing_gene_names"
            elif int(r.get("Unique Peptides (seq)") or 0) < 2:
                reason = "fewer_than_two_unique_sequences"
            candidates.append(
                dict(
                    gene=g,
                    group_id=r["id"],
                    source_genes=r["Gene Names"],
                    source_accessions=r["Uniprot"],
                    unique_sequences=int(r.get("Unique Peptides (seq)") or 0),
                    status=reason,
                )
            )
            if reason == "accepted":
                candidates[-1]["ratios"] = {
                    t: (
                        positive(r.get(f"Ratio H/M {t:g}h")),
                        int(r.get(f"Ratio H/M Count {t:g}h") or 0),
                    )
                    for t in TIMES
                }
    counts = Counter(c["gene"] for c in candidates if c["status"] == "accepted")
    for c in candidates:
        if c["status"] == "accepted" and counts[c["gene"]] != 1:
            c["status"] = "multiple_accepted_groups"
            c.pop("ratios", None)
    return candidates


def design_map(archive):
    design = {}
    for r in rows(archive, "experimentalDesign.txt"):
        if flagged(r["Invert H/M"]):
            raise ValueError("Unexpected inverted H/M design")
        name = r["Name"].lower()
        m = re.fullmatch(r"(cyto|nuc|no)(b)?\d+", name)
        if not m:
            continue
        prefix = {"cyto": "Cyto", "nuc": "Nuc", "no": "No"}[m[1]]
        t = float(r["Experiment"].removesuffix("h"))
        if t not in TIMES or name in design:
            raise ValueError("Unexpected or duplicate design entry")
        design[name] = (FRACTIONS[prefix], t, "b" if m[2] else "a")
    return design


def extract_fragments(archive, candidates, design):
    groups = {c["group_id"]: c for c in candidates if c["status"] == "accepted"}
    identified = defaultdict(set)
    fragments = []
    omitted = Counter()
    for r in rows(archive, "evidence.txt"):
        ids = split(r["Protein Group IDs"])
        relevant = ids & groups.keys()
        if not relevant:
            continue
        for gid in relevant:
            g = groups[gid]["gene"]
            reason = None
            if ids != {gid}:
                reason = "multiple_protein_groups"
            elif flagged(r.get("Reverse")) or flagged(r.get("Contaminant")):
                reason = "reverse_or_contaminant"
            elif {base_accession(a) for a in split(r["Uniprot"])} != {TARGETS[g]}:
                reason = "conflicting_or_missing_base_accessions"
            if reason:
                omitted[g, reason] += 1
                continue
            seq = r["Sequence"]
            if not seq:
                omitted[g, "missing_sequence_identifier"] += 1
                continue
            sid = hashlib.sha256(seq.encode()).hexdigest()[:16]
            identified[gid].add(sid)
            raw = r["Raw File"].removesuffix(".raw").lower()
            if raw not in design:
                omitted[g, "unmatched_raw_file"] += 1
                continue
            fraction, time, acquisition = design[raw]
            if r["Experiment"] != f"{time:g}h":
                omitted[g, "experiment_mismatch"] += 1
                continue
            ratio = positive(r["Ratio H/M"])
            if ratio is None:
                omitted[g, "missing_or_nonpositive_ratio"] += 1
                continue
            fragments.append(
                dict(
                    gene=g,
                    group_id=gid,
                    evidence_id=r["id"],
                    peptide_id=r["Peptide ID"],
                    sequence_id=sid,
                    raw_file=r["Raw File"],
                    gel_slice=r["Gel Slice"],
                    charge=r["Charge"],
                    modified_peptide_id=r["Mod. Peptide ID"],
                    fraction=fraction,
                    time_h=time,
                    acquisition=acquisition,
                    raw_H_over_M=ratio,
                    labeled_fraction=ratio / (1 + ratio),
                )
            )
    for gid, c in groups.items():
        c["identified_sequence_count"] = len(identified[gid])
        if len(identified[gid]) < 2:
            c["status"] = "fewer_than_two_unique_evidence_sequences"
    valid = {c["group_id"] for c in candidates if c["status"] == "accepted"}
    return [r for r in fragments if r["group_id"] in valid], omitted


def timepoints(fragments, accepted):
    by_seq = defaultdict(list)
    for r in fragments:
        k = (r["gene"], r["fraction"], r["time_h"], r["acquisition"], r["sequence_id"])
        by_seq[k].append(r["labeled_fraction"])
    by_acq = defaultdict(list)
    for (g, f, t, a, seq), values in by_seq.items():
        by_acq[g, f, t, a].append((seq, statistics.median(values)))
    by_time = defaultdict(list)
    for (g, f, t, a), values in by_acq.items():
        by_time[g, f, t].append((a, statistics.mean(v for _, v in values)))
    output = []
    for g in accepted:
        for f in FRACTIONS.values():
            for t in TIMES:
                acqs = by_time[g, f, t]
                seqs = {seq for gg, ff, tt, _, seq in by_seq if (gg, ff, tt) == (g, f, t)}
                nfrags = sum(
                    1 for r in fragments if (r["gene"], r["fraction"], r["time_h"]) == (g, f, t)
                )
                output.append(
                    dict(
                        gene=g,
                        fraction=f,
                        time_h=t,
                        sequences=len(seqs),
                        acquisitions=len(acqs),
                        fragments=nfrags,
                        eligible=len(seqs) >= 2,
                        labeled_fraction=statistics.mean(v for _, v in acqs) if acqs else None,
                    )
                )
    return output


def compare(times, forecasts):
    observations, scores = [], []
    for g in TARGETS:
        for fraction in FRACTIONS.values():
            ts = [
                r for r in times if r["gene"] == g and r["fraction"] == fraction and r["eligible"]
            ]
            eligible_score = (
                len(ts) >= 3
                and any(r["time_h"] <= 11 for r in ts)
                and any(r["time_h"] >= 27 for r in ts)
            )
            for model in ("cell", "raw", "typical"):
                matches = [r for r in forecasts if r["gene"] == g and r["model"] == model]
                if len(matches) != 1:
                    raise ValueError("Expected one frozen forecast per gene and model")
                k = float(matches[0]["intrinsic_h_inv"])
                mu = float(matches[0]["growth_h_inv"])
                for p in (1.0, 0.9, 0.8):
                    errors = []
                    for r in ts:
                        pred = p * -math.expm1(-(k + mu) * r["time_h"])
                        error = pred - r["labeled_fraction"]
                        errors.append(abs(error))
                        observations.append(
                            dict(
                                gene=g,
                                fraction=fraction,
                                time_h=r["time_h"],
                                model=model,
                                label_plateau=p,
                                predicted=pred,
                                observed=r["labeled_fraction"],
                                error=error,
                                sequences=r["sequences"],
                                acquisitions=r["acquisitions"],
                                summary_eligible=eligible_score,
                            )
                        )
                    scores.append(
                        dict(
                            gene=g,
                            fraction=fraction,
                            model=model,
                            label_plateau=p,
                            n_times=len(ts),
                            summary_eligible=eligible_score,
                            mae=statistics.mean(errors) if eligible_score else None,
                        )
                    )
    return observations, scores


def run(archive_path, output, forecasts_path):
    if sha256(archive_path) != SHA256:
        raise ValueError("Archive does not match the frozen PRIDE SHA-256")
    output.mkdir(parents=True, exist_ok=False)
    with forecasts_path.open(newline="", encoding="utf-8") as f:
        forecasts = list(csv.DictReader(f))
    with zipfile.ZipFile(archive_path) as z:
        candidates = group_candidates(z)
        design = design_map(z)
        fragments, omitted = extract_fragments(z, candidates, design)
    accepted = [c for c in candidates if c["status"] == "accepted"]
    coverage_fields = (
        "gene",
        "group_id",
        "source_genes",
        "source_accessions",
        "unique_sequences",
        "identified_sequence_count",
        "status",
    )
    write_csv(
        output / "coverage.csv",
        coverage_fields,
        ({k: c.get(k) for k in coverage_fields} for c in candidates),
    )
    ratio_rows = []
    for c in accepted:
        for t, (ratio, count) in c["ratios"].items():
            ratio_rows.append(
                dict(
                    gene=c["gene"],
                    group_id=c["group_id"],
                    time_h=t,
                    raw_H_over_M=ratio,
                    ratio_count=count,
                    labeled_fraction=ratio / (1 + ratio) if ratio else None,
                )
            )
    write_csv(
        output / "group_ratios.csv",
        ("gene", "group_id", "time_h", "raw_H_over_M", "ratio_count", "labeled_fraction"),
        ratio_rows,
    )
    write_csv(
        output / "fragments.csv",
        (
            "gene",
            "group_id",
            "evidence_id",
            "peptide_id",
            "sequence_id",
            "raw_file",
            "gel_slice",
            "charge",
            "modified_peptide_id",
            "fraction",
            "time_h",
            "acquisition",
            "raw_H_over_M",
            "labeled_fraction",
        ),
        fragments,
    )
    write_csv(
        output / "omissions.csv",
        ("gene", "reason", "rows"),
        (dict(gene=g, reason=reason, rows=n) for (g, reason), n in sorted(omitted.items())),
    )
    times = timepoints(fragments, [c["gene"] for c in accepted])
    write_csv(
        output / "timepoints.csv",
        (
            "gene",
            "fraction",
            "time_h",
            "sequences",
            "acquisitions",
            "fragments",
            "eligible",
            "labeled_fraction",
        ),
        times,
    )
    obs, scores = compare(times, forecasts)
    write_csv(
        output / "comparisons.csv",
        (
            "gene",
            "fraction",
            "time_h",
            "model",
            "label_plateau",
            "predicted",
            "observed",
            "error",
            "sequences",
            "acquisitions",
            "summary_eligible",
        ),
        obs,
    )
    write_csv(
        output / "scores.csv",
        ("gene", "fraction", "model", "label_plateau", "n_times", "summary_eligible", "mae"),
        scores,
    )
    summaries = []
    for model in ("cell", "raw", "typical"):
        for p in (1.0, 0.9, 0.8):
            vals = [
                r["mae"]
                for r in scores
                if r["fraction"] == "cytoplasm"
                and r["model"] == model
                and r["label_plateau"] == p
                and r["summary_eligible"]
            ]
            summaries.append(
                dict(
                    model=model,
                    label_plateau=p,
                    eligible_genes=len(vals),
                    mean_gene_mae=statistics.mean(vals) if vals else None,
                )
            )
    write_csv(
        output / "cytoplasm_summary.csv",
        ("model", "label_plateau", "eligible_genes", "mean_gene_mae"),
        summaries,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--forecasts",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "frozen" / "protein.csv",
    )
    args = parser.parse_args()
    run(args.archive, args.output, args.forecasts)
