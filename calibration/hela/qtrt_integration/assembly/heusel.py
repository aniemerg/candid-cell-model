"""Compare the frozen 1:1 TGT forecast with the Heusel 2020 SEC profiles."""

import argparse
from bisect import bisect_left
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import median

from openpyxl import load_workbook


FORECAST = Path(__file__).resolve().parents[1] / "frozen" / "assembly.csv"
FRACTIONS = range(1, 66)
PHASES = ("interphase", "mitosis")
STANDARDS = ((15.25, 1398), (24, 699), (31, 300), (39.275, 150), (47.5, 44), (53.5, 17))
PEAK_FIELDS = (
    "protein_id", "feature_id", "left_pp", "right_pp", "apex", "apex_mw", "monomer_sec",
    "monomer_mw", "in_complex", "area", "n_peptides_detected_in_peak", "peak_corr",
    "qvalue", "medianLog2FC.feature", "pBHadj.feature", "SEC_change",
)


def table(path, sheet, first_column):
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = workbook[sheet].values
        header = next(row for row in rows if first_column in row)
        yield from (dict(zip(header, row, strict=True)) for row in rows)
    finally:
        workbook.close()


def numeric(value):
    return isinstance(value, (float, int)) and not isinstance(value, bool) and math.isfinite(value)


def calibration(apexes):
    """Median apparent kDa per S2 apex, with log-linear interpolation internally."""
    positions = sorted(apexes)
    masses = [median(apexes[position]) for position in positions]

    def at(position):
        i = bisect_left(positions, position)
        if i < len(positions) and positions[i] == position:
            return masses[i]
        if not 0 < i < len(positions):
            return None
        t = (position - positions[i - 1]) / (positions[i] - positions[i - 1])
        return math.exp((1.0 - t) * math.log(masses[i - 1]) + t * math.log(masses[i]))

    return at


def cutoff(masses, threshold):
    """Last high-mass fraction for a threshold bracketed by the calibration."""
    higher = [f for f, mass in masses.items() if mass is not None and mass >= threshold]
    lower = [f for f, mass in masses.items() if mass is not None and mass < threshold]
    if not higher or not lower or max(higher) + 1 != min(lower):
        raise ValueError(f"No common internal division at {threshold:g} kDa")
    return max(higher)


def profile(row, phase, masses, twofold, midpoint, pair_window):
    intensities = [row.get(f"F{f}.{phase}.intensity.mean") for f in FRACTIONS]
    sem = [row.get(f"F{f}.{phase}.intensity.sem") for f in FRACTIONS]
    measured = [v for v in intensities if numeric(v) and v >= 0]
    total = math.fsum(measured)
    complete = len(measured) == len(FRACTIONS) and total > 0
    shares = [value / total for value in intensities] if complete else None

    def share(region):
        return math.fsum(shares[f - 1] for f in region) if complete else None

    last = midpoint
    summary = dict(
        phase=phase, measured_fractions=len(measured), measured_signal=total if measured else None,
        profile_complete=complete, twofold_last_fraction=twofold, midpoint_last_fraction=last,
        twofold_share=share(range(1, twofold + 1)), midpoint_early_share=share(range(1, last)),
        midpoint_share=share(range(1, last + 1)), midpoint_late_share=share(range(1, last + 2)),
        pair_window_share=share(pair_window),
    )
    series = [dict(
        phase=phase, fraction=f, apparent_kDa=masses[f],
        intensity_mean=mean if numeric(mean) else None, intensity_sem=error if numeric(error) else None,
        signal_share=shares[f - 1] if complete else None,
        above_twofold=f <= twofold, above_midpoint=f <= last, pair_window=f in pair_window,
    ) for f, mean, error in zip(FRACTIONS, intensities, sem, strict=True)]
    return summary, series, shares


def write_csv(path, records, fields=None):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def compare(s1, s2, out):
    forecasts = list(csv.DictReader(FORECAST.read_text(encoding="utf-8").splitlines()))
    genes = {row["accession"]: row for row in forecasts if row["variant"] == "direct"}
    matches = defaultdict(list)
    for row in table(s1, "ST1", "uniprot_id"):
        ids = str(row["uniprot_id"] or "")
        for accession in genes:
            if re.search(rf"(?<![A-Za-z0-9]){re.escape(accession)}(?![A-Za-z0-9])", ids):
                matches[accession].append(row)

    peaks, apexes = [], defaultdict(list)
    for row in table(s2, "ST2", "protein_id"):
        apex, mass = row["apex"], row["apex_mw"]
        if numeric(apex) and numeric(mass) and mass > 0:
            apexes[apex].append(mass)
        if row["protein_id"] in genes:
            peaks.append({field: row[field] for field in PEAK_FIELDS})
    apparent_mass = calibration(apexes)
    masses = {f: apparent_mass(f) for f in FRACTIONS}

    reference = next(iter(genes.values()))
    pair, midpoint_kDa = float(reference["pair_kDa"]), float(reference["midpoint_kDa"])
    midpoint = cutoff(masses, midpoint_kDa)
    window_lower, window_upper = pair / 1.25, pair * 1.25
    pair_window = [f for f, mass in masses.items() if mass is not None and window_lower <= mass <= window_upper]
    observations, series, shares = {}, [], {}
    for accession, gene in genes.items():
        found = matches[accession]
        exact = len(found) == 1 and found[0]["uniprot_id"] == accession
        row = found[0] if exact else {}
        mass = row.get("protein_mw")
        # When the target is missing, this threshold still describes the frozen mass choice.
        twofold_kDa = 2 * mass if numeric(mass) else float(gene["twofold_kDa"])
        twofold = cutoff(masses, twofold_kDa)
        for phase in PHASES:
            label = dict(gene=gene["gene"], accession=accession)
            summary, values, shares[accession, phase] = profile(row, phase, masses, twofold, midpoint, pair_window)
            observations[accession, phase] = dict(
                **label, unique_accession=exact, accession_rows=len(found), monomer_kDa=mass,
                monomer_fraction_index=row.get("monomer_fraction"), twofold_kDa=twofold_kDa, **summary,
            )
            series.extend(dict(**label, **value) for value in values)

    scores = []
    for row in forecasts:
        observed = observations[row["accession"], "interphase"]["midpoint_share"]
        forecast = float(row["paired_fraction"])
        error = forecast - observed if observed is not None else None
        scores.append(dict(variant=row["variant"], gene=row["gene"], accession=row["accession"],
                           paired_fraction=forecast, midpoint_share=observed, signed_error=error,
                           absolute_error=abs(error) if error is not None else None))
    overlap = {}
    for phase in PHASES:
        left, right = (shares[g, phase] for g in genes)
        overlap[phase] = (math.fsum(min(left[f - 1], right[f - 1]) for f in pair_window)
                          if left is not None and right is not None else None)
    by_variant = {}
    for variant in dict.fromkeys(row["variant"] for row in scores):
        errors = [row["absolute_error"] for row in scores
                  if row["variant"] == variant and row["absolute_error"] is not None]
        by_variant[variant] = dict(covered_genes=len(errors), mae=math.fsum(errors) / len(errors) if errors else None)

    out.mkdir(parents=True, exist_ok=False)
    write_csv(out / "profiles.csv", series)
    write_csv(out / "observations.csv", list(observations.values()))
    write_csv(out / "scores.csv", scores)
    write_csv(out / "peaks.csv", peaks, PEAK_FIELDS)
    write_csv(out / "calibration.csv", [dict(
        fraction=f, s2_apex_rows=len(apexes.get(f, ())), apparent_kDa=mass,
    ) for f, mass in masses.items()])
    standards = []
    for f, mass in STANDARDS:
        calibrated = apparent_mass(f)
        standards.append(dict(fraction=f, standard_kDa=mass, apparent_kDa=calibrated,
                              apparent_over_standard=calibrated / mass if calibrated is not None else None))
    input_sha256 = {name: hashlib.sha256(path.read_bytes()).hexdigest()
                    for name, path in (("table_s1", s1), ("table_s2", s2), ("forecast", FORECAST))}
    report = dict(midpoint_kDa=midpoint_kDa, midpoint_last_fraction=midpoint,
                  pair_window_kDa=[window_lower, window_upper], pair_window_fractions=pair_window,
                  pair_window_overlap=overlap, interphase_forecast_error=by_variant, standards=standards,
                  input_sha256=input_sha256)
    (out / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("s1", type=Path, help="Heusel Table S1 workbook")
    parser.add_argument("s2", type=Path, help="Heusel Table S2 workbook")
    parser.add_argument("output", type=Path, help="New directory for the numerical results")
    args = parser.parse_args()
    compare(args.s1, args.s2, args.output)
