"""Compare QTRT SEC signal in growing HeLa CCL2 with the frozen forecasts."""

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
from math import fsum, isfinite
from pathlib import Path
from statistics import median


FORECAST = Path(__file__).resolve().parents[1] / "frozen" / "assembly.csv"
FRACTIONS = tuple(range(1, 71))


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream)


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def calibrations(path):
    runs = defaultdict(dict)
    for row in read_csv(path):
        rep = row["replicate"]
        fraction, mass = int(row["fraction"]), float(row["apparent_kDa"])
        if fraction in runs[rep] or not isfinite(mass) or mass <= 0.0:
            raise ValueError(f"Expected a unique positive mass for {rep}, fraction {fraction}")
        runs[rep][fraction] = mass
    if len(runs) != 3 or any(set(run) != set(FRACTIONS) for run in runs.values()):
        raise ValueError("Expected three complete CCL2 calibrations with fractions 1–70")
    return dict(sorted(runs.items()))


def peptide_profiles(rows):
    by_peptide = defaultdict(list)
    for (gene, rep, f, peptide, _), quantities in rows.items():
        by_peptide[gene, rep, f, peptide].append(fsum(quantities))
    profiles = defaultdict(lambda: defaultdict(dict))
    for (gene, rep, f, peptide), quantities in by_peptide.items():
        profiles[gene, rep][peptide][f] = fsum(quantities)
    return profiles


def signals(path, genes, runs):
    all_rows, strict_rows = defaultdict(list), defaultdict(list)
    for row in read_csv(path):
        gene, rep, f = row["gene"], row["replicate"], int(row["fraction"])
        peptide, precursor = row["peptide"], row["precursor"]
        quantity = float(row["quantity"])
        qvalue = float(row["qvalue"]) if row["qvalue"].strip() else None
        if (
            gene not in genes
            or rep not in runs
            or f not in runs[rep]
            or not peptide
            or not precursor
            or not isfinite(quantity)
            or quantity < 0.0
            or (qvalue is not None and not 0.0 <= qvalue <= 1.0)
        ):
            raise ValueError(f"Invalid detection for {gene}, {rep}, fraction {f}")
        if quantity == 0.0:
            continue
        key = gene, rep, f, peptide, precursor
        all_rows[key].append(quantity)
        if qvalue is not None and qvalue <= 0.01:
            strict_rows[key].append(quantity)
    return peptide_profiles(all_rows), peptide_profiles(strict_rows)


def sum_profiles(profiles):
    fractions = defaultdict(list)
    for profile in profiles.values():
        for f, signal in profile.items():
            fractions[f].append(signal)
    return {f: fsum(values) for f, values in fractions.items()}


def region_masks(masses, forecast):
    midpoint = float(forecast["midpoint_kDa"])
    high = tuple(f for f in FRACTIONS if masses[f] >= midpoint)
    cut = len(high)
    if not 0 < cut < len(FRACTIONS) or high != FRACTIONS[:cut]:
        raise ValueError("Midpoint must divide each run into contiguous high- and low-mass regions")
    twofold, pair = (float(forecast[key]) for key in ("twofold_kDa", "pair_kDa"))
    return {
        "midpoint": set(high),
        "midpoint_early": set(FRACTIONS[: cut - 1]),
        "midpoint_late": set(FRACTIONS[: cut + 1]),
        "twofold": {f for f in FRACTIONS if masses[f] >= twofold},
        "pair_window": {f for f in FRACTIONS if pair / 1.25 <= masses[f] <= pair * 1.25},
    }


def share(profile, region):
    total = fsum(profile.values())
    return fsum(profile[f] for f in sorted(region & profile.keys())) / total if total else None


def overlap(replicate, left, right, window):
    shared = left.keys() & right.keys()
    shared_window = sorted(shared & window)
    left_total, right_total = fsum(left.values()), fsum(right.values())
    return dict(
        replicate=replicate,
        left_measured=len(left),
        right_measured=len(right),
        shared_measured=len(shared),
        window_fractions=len(window),
        shared_window=len(shared_window),
        overlap=fsum(min(left[f] / left_total, right[f] / right_total) for f in shared_window)
        if shared_window
        else None,
    )


def compare(inputs, output):
    runs_path, signals_path = inputs / "runs.csv", inputs / "signals.csv"
    forecasts = list(read_csv(FORECAST))
    genes = {row["gene"]: row for row in forecasts if row["variant"] == "direct"}
    runs = calibrations(runs_path)
    all_profiles, strict_profiles = signals(signals_path, genes, runs)
    fractions, regions, ranking, overlaps = [], [], [], []
    primary = defaultdict(list)
    for rep, masses in runs.items():
        main = {}
        for gene, forecast in genes.items():
            label = dict(gene=gene, replicate=rep)
            masks = region_masks(masses, forecast)
            peptides = all_profiles[gene, rep]
            ordered = sorted(peptides, key=lambda p: (-fsum(peptides[p].values()), p))
            selected = {p: peptides[p] for p in ordered[:3]}
            strict = {
                p: strict_profiles[gene, rep][p]
                for p in selected
                if p in strict_profiles[gene, rep]
            }
            ranking.append(
                dict(**label, peptides_seen=len(ordered), top_peptides=";".join(selected))
            )
            for method, cohort in (("top3", selected), ("all", peptides), ("top3_q01", strict)):
                combined = sum_profiles(cohort)
                supported = len(cohort) >= 2
                complete = len(combined) == len(FRACTIONS)
                if method == "top3":
                    main[gene] = combined
                    if complete and supported:
                        primary[gene].append(share(combined, masks["midpoint"]))
                for f in FRACTIONS:
                    fractions.append(
                        dict(
                            **label,
                            method=method,
                            fraction=f,
                            apparent_kDa=masses[f],
                            quantity=combined.get(f),
                            peptides_measured=sum(f in p for p in cohort.values()),
                        )
                    )
                for region, mask in masks.items():
                    measured_in = len(mask & combined.keys())
                    per_peptide = (
                        [share(p, mask) for p in cohort.values()] if method == "top3" else []
                    )
                    regions.append(
                        dict(
                            **label,
                            method=method,
                            region=region,
                            region_fractions=len(mask),
                            measured_in=measured_in,
                            measured_outside=len(combined) - measured_in,
                            peptides=len(cohort),
                            supported=supported,
                            complete=complete,
                            detected_share=share(combined, mask),
                            equal_peptide_share=fsum(per_peptide) / len(per_peptide)
                            if per_peptide
                            else None,
                            peptide_share_min=min(per_peptide) if per_peptide else None,
                            peptide_share_max=max(per_peptide) if per_peptide else None,
                        )
                    )
        left, right = (main[gene] for gene in genes)
        overlaps.append(overlap(rep, left, right, masks["pair_window"]))

    scores = []
    for row in forecasts:
        gene, variant, predicted = row["gene"], row["variant"], float(row["paired_fraction"])
        values = primary[gene]
        observed = median(values) if len(values) >= 2 else None
        error = predicted - observed if observed is not None else None
        scores.append(
            dict(
                variant=variant,
                gene=gene,
                complete_supported_replicates=len(values),
                paired_fraction=predicted,
                midpoint_share=observed,
                signed_error=error,
                absolute_error=abs(error) if error is not None else None,
            )
        )
    summary = {}
    for variant in dict.fromkeys(row["variant"] for row in scores):
        errors = [
            row["absolute_error"]
            for row in scores
            if row["variant"] == variant and row["absolute_error"] is not None
        ]
        summary[variant] = dict(
            covered_genes=len(errors), mae=fsum(errors) / len(errors) if errors else None
        )
    report = dict(
        forecast_error=summary,
        input_sha256={
            name: sha256(path.read_bytes()).hexdigest()
            for name, path in (
                ("runs", runs_path),
                ("signals", signals_path),
                ("forecast", FORECAST),
            )
        },
    )
    output.mkdir(parents=True, exist_ok=False)
    for name, rows in (
        ("profiles", fractions),
        ("shares", regions),
        ("peptides", ranking),
        ("pair_window_overlap", overlaps),
        ("scores", scores),
    ):
        write_csv(output / f"{name}.csv", rows)
    (output / "summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="Directory of compact runs.csv and signals.csv")
    parser.add_argument("output", type=Path, help="New output directory")
    args = parser.parse_args()
    compare(args.inputs, args.output)
