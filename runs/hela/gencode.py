"""Additional gene identities for the frozen HeLa-S3 ENCODE counts.

The original libraries ENCSR000CPR were quantified on GENCODE V29.
Use the UCSC V29 attributes table, an exact unique coding symbol and
the full versioned ID present in both positive TPM measurements. No new
measurements are imported. Ambiguous, unexpressed, and renamed genes
remain unassigned by this join. No inference by nearest protein name.

    python -m runs.hela.gencode wgEncodeGencodeAttrsV29.txt.gz wgEncodeGencodeCompV29.txt.gz
"""

import argparse
import csv
import gzip
import hashlib
from collections import defaultdict
from pathlib import Path

from . import promotion as p

SOURCE = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV29.txt.gz"
DIGEST = "0e8ff6158e9891f131c5d36b86ad6e8561a0a438c75dedbc819e84b92909698e"
LOCATION = SOURCE.replace("Attrs", "Comp")
COMP_DIGEST = "6b4bef4f8ed65da1bd495027f336f6b8db66bf07353e868ac9baf6c1b2a4321c"
TABLE = Path(__file__).with_name("encode_names.tsv")


def generate(source, locations, output=TABLE):
    with open(source, "rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != DIGEST:
            raise ValueError("Unexpected UCSC GENCODE V29 attributes snapshot")
    # TUBB has seven alternative haplotypes in this release. Select
    # transcripts on the primary chromosomes and never sum alternative
    # or fix-patch genes into one TPM value. ORAI1 is another such case.
    with open(locations, "rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != COMP_DIGEST:
            raise ValueError("Unexpected GENCODE V29 comprehensive table")
    chroms = {f"chr{k}" for k in (*range(1, 23), "X", "Y")}
    with gzip.open(locations, "rt", encoding="utf-8") as raw:
        primary = {row[1] for row in csv.reader(raw, delimiter="\t") if row[2] in chroms}
    names = defaultdict(set)
    symbols = defaultdict(set)
    with gzip.open(source, "rt", encoding="utf-8") as raw:
        for gene, name, group, _, transcript, *_ in csv.reader(raw, delimiter="\t"):
            if group == "protein_coding" and transcript in primary:
                names[name].add(gene)
                symbols[gene].add(name)
    calibration = p.ROOT / "calibration/hela"
    measured = p._groups(calibration, p.ENCODE, "gene_id")
    earlier = p._groups(calibration, p.NAGARAJ, "gene_symbol")
    expressed = p._groups(calibration / "frozen", "turnover/maintenance.csv.gz", "gene")
    rows = []
    for symbol, proteins in sorted(expressed.items()):
        if len(proteins) != 1 or len(names[symbol]) != 1:
            continue
        if len(earlier.get(symbol, ())) == 1 and float(earlier[symbol][0]["fraction"]) > 0:
            continue
        gene, = names[symbol]
        if len(symbols[gene]) != 1 or len(measured.get(gene, ())) != 1:
            continue
        observed, = measured[gene]
        if all(float(observed[key]) > 0 for key in ("tpm_rep1", "tpm_rep2")):
            rows.append((symbol, gene))
    with open(output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("gene", "gene_id"))
        writer.writerows(rows)
    return len(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help=SOURCE)
    parser.add_argument("locations", type=Path, help=LOCATION)
    parser.add_argument("--output", type=Path, default=TABLE)
    options = parser.parse_args()
    print(generate(options.source, options.locations, options.output))
