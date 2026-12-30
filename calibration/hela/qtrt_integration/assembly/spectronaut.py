"""Keep the CCL2 sizing grid and two single-accession signal profiles.

Stream only the two specified data members from the pinned Zenodo release.
No downloaded code is executed and no files are unpacked to the worktree.
Peptide and precursor sequences are never written.
"""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import re
import tarfile

ARCHIVE = "f283593ed50bdd41d31a837e7e8cfb50e01d0dfbcf43da1adf9a8b1316e68a78"
BASE = "raw/sec_swath_ms/"
GRID = BASE + "ccl2kyoto_sec_mw_spectronaut.csv"
QUANT = BASE + "20181028_021159_SEC_HeLa_CCL2_Kyoto/Report_Peptide Quant (Normal).xls"
TARGETS = {"Q9BXR0": "QTRT1", "Q9H974": "QTRT2"}
PREFIXES = tuple(a.encode() for a in TARGETS)


def write(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as f:
        output = csv.writer(f, lineterminator="\n")
        output.writerow(fields)
        output.writerows(rows)


def calibration(stream):
    rows = csv.DictReader(io.StringIO(stream.read().decode("utf-8-sig")))
    grid = {}
    excluded = set()
    for r in rows:
        if r["condition_id"].lower() != "ccl2":
            excluded.add(r["run_id"])
            continue
        run = r["run_id"]
        mass = float(r["sec_mw"]) / 1000
        if run in grid or not math.isfinite(mass) or mass <= 0:
            raise ValueError("Invalid SEC grid")
        grid[run] = (int(r["replicate_id"]), int(r["sec_id"]), mass)
    if sorted((v[0], v[1]) for v in grid.values()) != [
        (i, j) for i in range(1, 4) for j in range(1, 71)
    ]:
        raise ValueError("Expected three 70-fraction CCL2 profiles")
    return grid, excluded


def quantities(stream, grid, excluded):
    names = stream.readline().decode("utf-8-sig").strip().split("\t")
    header = [
        "R.FileName",
        "PG.ProteinAccessions",
        "EG.StrippedSequence",
        "EG.PrecursorId",
        "FG.Quantity",
        "EG.Qvalue",
    ]
    indices = [names.index(key) for key in header]
    signals = []
    counts = Counter()
    seen = set()
    peptide_ids = {g: {} for g in TARGETS.values()}
    precursor_ids = {g: {} for g in TARGETS.values()}
    for line in stream:
        # The input is an unquoted tab-delimited Spectronaut report.
        seen.add(line.split(b"\t", 2)[1])
        if not (PREFIXES[0] in line or PREFIXES[1] in line):
            continue
        pieces = line.decode("utf-8").rstrip("\r\n").split("\t")
        run, group, pep, prec, amount, qv = [pieces[i].strip('"') for i in indices]
        if run not in grid:
            if run in excluded:
                counts["other_condition_rows"] += 1
            elif "unfract" in run.lower():
                counts["unfractionated_rows"] += 1
            elif "_CCL2_" in run:
                # A separate acquisition date is absent from the authors'
                # calibration. Never substitute a similarly named fraction.
                counts["uncalibrated_CCL2_rows"] += 1
            else:
                counts["uncalibrated_other_rows"] += 1
            continue
        ids = {re.sub(r"-[0-9]+$", "", a.strip()) for a in re.split("[;,]", group) if a.strip()}
        if len(ids) != 1 or next(iter(ids)) not in TARGETS:
            counts["ambiguous_or_other_accession_group"] += 1
            continue
        g = TARGETS[next(iter(ids))]
        counts[g + "_unique_rows"] += 1
        if not pep or not prec:
            counts[g + "_missing_identity"] += 1
            continue
        try:
            amount = float(amount)
        except ValueError:
            amount = math.nan
        if not math.isfinite(amount) or amount < 0:
            counts[g + "_missing_or_invalid_quantity"] += 1
            continue
        try:
            qv = float(qv)
        except ValueError:
            qv = math.nan
        if not (0 <= qv <= 1):
            counts[g + "_missing_or_invalid_qvalue"] += 1
            qv = None
        i, j, _ = grid[run]
        label = peptide_ids[g].setdefault(pep, f"P{len(peptide_ids[g]) + 1:02d}")
        precursor = precursor_ids[g].setdefault(prec, f"C{len(precursor_ids[g]) + 1:02d}")
        counts[g + ("_positive" if amount > 0 else "_reported_zero")] += 1
        signals.append((g, i, j, label, precursor, amount, qv))
    for rep in (1, 2, 3):
        counts[f"CCL2_rep{rep}_calibrated_runs_in_report"] = sum(
            run.encode() in seen for run, (i, _, _) in grid.items() if i == rep
        )
    return sorted(signals, key=lambda x: x[:5]), dict(sorted(counts.items()))


def main(archive, out):
    h = sha256()
    with archive.open("rb") as f:
        for data in iter(lambda: f.read(4 << 20), b""):
            h.update(data)
    if h.hexdigest() != ARCHIVE:
        raise ValueError("Expected raw.tgz from Zenodo 19733975")
    runs = signals = None
    with tarfile.open(archive, "r|gz") as tf:
        for item in tf:
            if item.isfile() and item.name == GRID:
                runs, excluded = calibration(tf.extractfile(item))
            elif item.isfile() and item.name == QUANT:
                if runs is None:
                    raise ValueError("Missing run calibration before quantification")
                signals, counts = quantities(tf.extractfile(item), runs, excluded)
                break
    if signals is None:
        raise ValueError("Quantification member missing")
    out.mkdir(parents=True, exist_ok=False)
    write(out / "runs.csv", sorted(runs.values()), ["replicate", "fraction", "apparent_kDa"])
    write(
        out / "signals.csv",
        signals,
        ["gene", "replicate", "fraction", "peptide", "precursor", "quantity", "qvalue"],
    )
    info = dict(
        article="https://doi.org/10.1038/s44320-026-00228-3",
        raw="https://zenodo.org/records/19733975/files/raw.tgz",
        sha256=ARCHIVE,
        calibration=GRID,
        quantification=QUANT,
        accessions=TARGETS,
        calibration_units="sec_mw in Da, divided by 1000 for kDa",
        counts=counts,
    )
    (out / "source.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    print(counts)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    main(args.archive, args.out)
