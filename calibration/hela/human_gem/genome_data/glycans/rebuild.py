"""Count detected HeLa N-glycosylation sites from Turiák et al. Tables S1 and S2."""

import argparse
import csv
import gzip
import hashlib
import io
import math
import re
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[2] / "frozen"
S1_DIGEST = "e5c1e0f09ee84e0f9b791346577cfbc4a2844478330b73d605bfcc1e0ec7a55b"
S2_DIGEST = "a764fa81d0f40bfb815519e31d11a8fe3a2637a3489b651b33f866b0c824eb56"
COPIES_DIGEST = "6488cacff642675abf88303a2d85ae4fbd365ae7423065f72c1685cd32774dc8"
TURNOVER_DIGEST = "734da5ec1965635b572e640483a31838583fed1a7efd6aea2802e723d246a0c3"
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def checked_bytes(path, expected):
    data = path.read_bytes()
    observed = hashlib.sha256(data).hexdigest()
    if observed != expected:
        raise ValueError(f"Unexpected source digest for {path.name}: {observed}")
    return data


def sheet_rows(path, digest, columns):
    """Read just the selected columns in the pinned supplement's second XML sheet."""
    with ZipFile(io.BytesIO(checked_bytes(path, digest))) as book:
        strings = ["".join(text.text or "" for text in item.findall(".//s:t", NS))
                   for item in ET.fromstring(book.read("xl/sharedStrings.xml")).findall("s:si", NS)]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet2.xml"))
        for row in sheet.findall(".//s:sheetData/s:row", NS):
            result = {}
            for column in columns:
                cell = row.find(f's:c[@r="{column}{row.get("r")}"]', NS)
                if cell is not None and (value := cell.findtext("s:v", namespaces=NS)) is not None:
                    result[column] = (strings[int(value)] if cell.get("t") == "s" else value).strip()
            yield result


def load_frozen(path, digest):
    data = gzip.decompress(checked_bytes(FROZEN / path, digest)).decode("utf-8")
    rows = list(csv.DictReader(io.StringIO(data)))
    by_accession = {row["accession"]: row for row in rows}
    if len(rows) != len(by_accession):
        raise ValueError(f"Duplicate frozen accessions in {path}")
    return by_accession


def detected_sites(s1, s2):
    reported = defaultdict(list)
    for row in sheet_rows(s2, S2_DIGEST, ("A", "C")):
        name = row.get("A", "")
        if name.endswith("_HUMAN"):
            reported[name].append(int(row["C"]))
    print(f"S2: {len(reported)} human protein labels, {sum(map(len, reported.values()))} reports, "
          f"{sum(len(set(x)) for x in reported.values())} unique protein positions")

    identifiers = defaultdict(set)
    for row in sheet_rows(s1, S1_DIGEST, ("A", "B", "K")):
        if row.get("A") not in reported:
            continue
        identifier = re.match(r"^>(?:sp|tr)\|([^|]+)\|(\S+)", row["B"])
        if identifier is None or identifier[2] != row["A"]:
            raise ValueError(f"S1 label does not agree with its FASTA header for {row['A']}")
        identifiers[row["A"]].add((identifier[1], int(row["K"])))

    by_accession = defaultdict(set)
    lengths = {}
    for name, positions in sorted(reported.items()):
        if len(identifiers[name]) != 1:
            raise ValueError(f"No unique S1 accession and length for {name}")
        accession, length = next(iter(identifiers[name]))
        if min(positions) < 1 or max(positions) > length:
            raise ValueError(f"S2 site outside S1 sequence length for {name}")
        if accession in lengths and lengths[accession] != length:
            raise ValueError(f"Conflicting S1 sequence lengths for {accession}")
        lengths[accession] = length
        by_accession[accession].update(positions)
    return by_accession, lengths


def report(counts, copies, turnover):
    def is_cytosol_translated(row):
        return not any(gene.strip().startswith("MT-") for gene in row["gene"].split(";"))

    cytosol = {accession: float(row["synthesis_chains_h"]) for accession, row in turnover.items()
               if is_cytosol_translated(row)}
    residues = math.fsum(chains * int(copies[accession]["aa"]) for accession, chains in cytosol.items())
    transfers = math.fsum(cytosol[accession] * n for accession, n in counts.items())
    print(f"Mapped {len(counts)} proteins and {sum(counts.values())} sites")
    print(f"Frozen assigned cytosolic synthesis: {residues:.9g} residues/cell/h")
    print(f"Detected sites, occupied fraction 1: {transfers:.9g} sites/cell/h "
          f"or {transfers / residues:.9g} sites/synthesized residue")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--s1", type=Path, required=True, help="original protein identification supplement")
    parser.add_argument("--s2", type=Path, required=True, help="original human glycopeptide supplement")
    args = parser.parse_args()
    sites, lengths = detected_sites(args.s1, args.s2)
    copies = load_frozen("abundance/copies.csv.gz", COPIES_DIGEST)
    turnover = load_frozen("turnover/maintenance.csv.gz", TURNOVER_DIGEST)
    counts = {}
    for accession, positions in sorted(sites.items()):
        if accession not in copies or accession not in turnover:
            print(f"No frozen accession: {accession} ({len(positions)} sites)")
        elif int(copies[accession]["aa"]) != lengths[accession]:
            print(f"Frozen chain length differs: {accession} ({len(positions)} sites)")
        else:
            counts[accession] = len(positions)
    report(counts, copies, turnover)

    with (HERE / "sites.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("accession", "sites"))
        writer.writerows(counts.items())


if __name__ == "__main__":
    main()
