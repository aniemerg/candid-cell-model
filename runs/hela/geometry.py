"""Generate representative transcript geometry for HeLa cohorts.

The input is the UCSC hg38 ncbiRefSeqSelect snapshot used by
runs.transcript_parameters (13 August 2025). The accession is a
representative transcript for each exact coding-length match. HeLa
gene-level expression leaves transcript usage unresolved. GENCODE V29
fills missing RefSeq Select matches using a unique primary-chromosome
coding locus and complete CDS of exactly the frozen protein length.
The V29 attributes and comprehensive coordinates come from
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV29.txt.gz
and https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV29.txt.gz.
Tied matching transcripts use the actual transcript nearest the median
span and exonic length, with accession as a deterministic final tie-break.
This is a representative geometry, with isoform usage unresolved. No
sequence or abundance is written to the geometry table.

    python -m runs.hela.geometry ncbiRefSeqSelect.txt.gz \
      --gencode-attrs wgEncodeGencodeAttrsV29.txt.gz \
      --gencode-comp wgEncodeGencodeCompV29.txt.gz
"""

import csv
import gzip
import hashlib
import re
from statistics import median
from functools import lru_cache
from pathlib import Path
from typing import Iterable


SOURCE_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqSelect.txt.gz"
SOURCE_SHA256 = "c57ad06a75bf02c48a69ea233fa814e9f7d653b9b586d7f81435729cc1f49828"
ABUNDANCE = Path(__file__).resolve().parents[2] / "calibration/hela/frozen/abundance/copies.csv.gz"
TABLE = Path(__file__).with_name("transcript_geometry.tsv")
COLUMNS = ("gene", "refseq", "span_nt", "exon_count", "exonic_nt", "terminal_exon_nt")
# Nuclear Pol II geometry uses the primary chromosomes and excludes
# mitochondrial transcription as well as patches and alternate contigs.
NUCLEAR_CHROMOSOMES = frozenset([*(f"chr{i}" for i in range(1, 23)), "chrX", "chrY"])
SYMBOL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
REFSEQ_CODING = re.compile(r"NM_[0-9]+\.[0-9]+")
GENCODE_CODING = re.compile(r"ENST[0-9]+\.[0-9]+")
GENCODE_ATTRS_SHA256 = "0e8ff6158e9891f131c5d36b86ad6e8561a0a438c75dedbc819e84b92909698e"
GENCODE_COMP_SHA256 = "6b4bef4f8ed65da1bd495027f336f6b8db66bf07353e868ac9baf6c1b2a4321c"


def _amino_acid_length(value):
    """Accept integral amino-acid lengths, including numeric CSV values."""
    try:
        number = float(value)
        length = int(number)
    except (TypeError, ValueError, OverflowError):
        return None
    return length if length > 0 and length == number else None


@lru_cache(maxsize=1)
def frozen_gene_lengths():
    """Exact gene symbols with a single frozen protein and peptide length."""
    matches = {}
    with gzip.open(ABUNDANCE, "rt", encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source):
            gene = row["gene"]
            aa = _amino_acid_length(row["aa"])
            if SYMBOL.fullmatch(gene) and row["accession"] and aa is not None:
                matches.setdefault(gene, set()).add((row["accession"], aa))
    return {gene: next(iter(pairs))[1] for gene, pairs in matches.items() if len(pairs) == 1}


def _coordinates(field):
    """Parse a UCSC comma-separated list, allowing its trailing comma."""
    return tuple(int(value) for value in field.removesuffix(",").split(","))


def _geometry(row, aa, *, gencode=False):
    # genePredExt database order starts with UCSC's bin. Coordinates
    # are 0-based half-open, including the stop in the RefSeq CDS.
    (
        _, accession, chrom, strand, tx_start, tx_end, cds_start, cds_end,
        count, starts, ends, _, gene, cds_start_status, cds_end_status, frames,
    ) = row
    if (chrom not in NUCLEAR_CHROMOSOMES or strand not in ("+", "-")
            or not (GENCODE_CODING if gencode else REFSEQ_CODING).fullmatch(accession)
            or (cds_start_status, cds_end_status) != ("cmpl", "cmpl")):
        return None
    try:
        tx_start, tx_end, cds_start, cds_end, count = map(
            int, (tx_start, tx_end, cds_start, cds_end, count)
        )
        starts, ends, frames = map(_coordinates, (starts, ends, frames))
    except ValueError:
        return None
    if not (0 < count == len(starts) == len(ends) == len(frames)
            and 0 <= tx_start <= cds_start < cds_end <= tx_end
            and starts[0] == tx_start and ends[-1] == tx_end):
        return None
    if any(end >= next_start for end, next_start in zip(ends[:-1], starts[1:], strict=True)):
        return None
    exons = tuple(zip(starts, ends, strict=True))
    if not all(tx_start <= start < end <= tx_end for start, end in exons):
        return None
    coding = tuple(max(0, min(end, cds_end) - max(start, cds_start)) for start, end in exons)
    if (sum(coding) != 3 * (aa + 1)
            or not all((frame in (0, 1, 2)) if length else frame == -1
                       for frame, length in zip(frames, coding, strict=True))
            or not any(start <= cds_start < end for start, end in exons)
            or not any(start < cds_end <= end for start, end in exons)):
        return None
    lengths = tuple(end - start for start, end in exons)
    terminal = lengths[-1] if strand == "+" else lengths[0]
    return gene, accession, tx_end - tx_start, count, sum(lengths), terminal


def _gencode(attrs, comp, lengths):
    """Return exact coding-length candidates at unique GENCODE loci."""
    for path, expected in ((attrs, GENCODE_ATTRS_SHA256), (comp, GENCODE_COMP_SHA256)):
        with open(path, "rb") as raw:
            if hashlib.file_digest(raw, "sha256").hexdigest() != expected:
                raise ValueError(f"Unexpected UCSC GENCODE V29 snapshot: {path}")
    transcripts, primary = {}, set()
    with gzip.open(comp, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if len(row) != 16 or row[2] not in NUCLEAR_CHROMOSOMES or row[12] not in lengths:
                continue
            primary.add(row[1])
            result = _geometry(row, lengths[row[12]], gencode=True)
            if result is not None:
                transcripts[row[1]] = result
    loci, accepted = {}, {}
    with gzip.open(attrs, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if (len(row) < 7 or row[1] not in lengths or row[2] != "protein_coding"
                    or row[4] not in primary):
                continue
            gene_id, symbol, _, _, transcript = row[:5]
            # Check the locus even for isoforms whose coding length differs.
            loci.setdefault(symbol, set()).add(gene_id)
            result = transcripts.get(transcript)
            if result is not None and result[0] == symbol:
                accepted.setdefault(symbol, []).append(result)
    chosen, ties = {}, 0
    for gene, rows in accepted.items():
        if len(loci.get(gene, ())) != 1:
            continue
        ties += len(rows) > 1
        middle_span = median(r[2] for r in rows)
        middle_exonic = median(r[4] for r in rows)
        chosen[gene] = min(rows, key=lambda r: (abs(r[2] - middle_span),
                                                 abs(r[4] - middle_exonic), r[1]))
    return chosen, ties


def generate(source, genes: Iterable[tuple[str, int]], destination=TABLE, *,
             gencode_attrs=None, gencode_comp=None):
    """Write sorted geometry for unambiguous matches among supplied cohorts.

    The input gene symbol and positive integer protein length must
    agree with the unique frozen HeLa protein. The return value is the
    number of table rows.
    """
    lengths = frozen_gene_lengths()
    selected = set()
    for gene, aa in genes:
        length = _amino_acid_length(aa)
        if length is not None and lengths.get(gene) == length:
            selected.add(gene)

    with open(source, "rb") as raw:
        digest = hashlib.file_digest(raw, "sha256").hexdigest()
    if digest != SOURCE_SHA256:
        raise ValueError(f"Unexpected UCSC ncbiRefSeqSelect SHA-256: {digest}")

    candidates = {}
    ambiguous = set()
    with gzip.open(source, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if len(row) != 16 or row[12] not in selected or row[12] in ambiguous:
                continue
            gene = row[12]
            result = _geometry(row, lengths[gene])
            if result is None:
                continue
            if gene in candidates:
                del candidates[gene]
                ambiguous.add(gene)
            else:
                candidates[gene] = result

    if (gencode_attrs is None) != (gencode_comp is None):
        raise ValueError("Supply both GENCODE V29 inputs")
    if gencode_attrs is not None:
        remaining = {g: lengths[g] for g in selected if g not in candidates}
        additional, ties = _gencode(gencode_attrs, gencode_comp, remaining)
        candidates.update(additional)
        print(f"GENCODE representative matches: {len(additional)}, tied isoform sets: {ties}")
    with open(destination, "w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(candidates[gene] for gene in sorted(candidates))
    profiles.cache_clear()
    _length_bins.cache_clear()
    effective_profile.cache_clear()
    return len(candidates)


@lru_cache
def profiles(path=TABLE):
    """Read native-order geometry. The legacy refseq column can hold ENST IDs."""
    result = {}
    with open(path, encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError(f"Unexpected geometry columns in {path}")
        for row in reader:
            span, exon_count, exonic_nt, terminal = (
                int(row[key]) for key in ("span_nt", "exon_count", "exonic_nt", "terminal_exon_nt")
            )
            # Borrow the native median 1.5 kb/min (Veloso et al.,
            # PMID 24714810), one elongation wait and unit pause,
            # residual processing and pair-passage rates on the donor T.
            processing = "occupied" if exon_count > 1 else "intronless"
            result[row["gene"]] = (
                row["refseq"], span, exon_count, exonic_nt,
                1.5, 1, 1, processing, 1, "pair", 1, terminal if exon_count > 1 else 0,
            )
    return result


@lru_cache(maxsize=1)
def _length_bins():
    """Summarize the exact geometry table by powers-of-two peptide length."""
    from collections import defaultdict
    bins = defaultdict(list)
    lengths = frozen_gene_lengths()
    for gene, row in profiles().items():
        aa = lengths.get(gene)
        if aa is None:
            continue
        _, span, exons, exonic = row[:4]
        intron = (span - exonic) / max(1, exons - 1)
        bins[aa.bit_length() - 1].append((max(0, exonic - 3 * (aa + 1)),
                                         exons, max(0., intron), row[11]))
    return {key: tuple(median(v) for v in zip(*rows, strict=True)) for key, rows in bins.items()}


@lru_cache(maxsize=4096)
def effective_profile(aa):
    """Borrow length-bin medians when transcript architecture is unresolved.

    UTR length, exon count and mean intron length come from matched exact
    profiles within the nearest power-of-two peptide-length bin. The
    synthetic identifier records the bin and never denotes a real RNA.
    Bulk expression cohorts use their effective mean peptide length.
    """
    aa = _amino_acid_length(round(aa))
    if aa is None:
        raise ValueError("Positive protein length required for effective RNA geometry")
    bins = _length_bins()
    if not bins:
        raise ValueError("Exact transcript profiles are required for length-conditioned fallback")
    key = min(bins, key=lambda k: (abs(k - (aa.bit_length() - 1)), k))
    utr, exon_count, intron_nt, terminal_nt = bins[key]
    count = max(1, round(exon_count))
    exonic = max(3 * (aa + 1), round(3 * (aa + 1) + utr))
    span = max(exonic, round(exonic + (count - 1) * intron_nt))
    terminal = min(exonic, max(1, round(terminal_nt))) if count > 1 else 0
    return (f"effective:length-bin-{key}", span, count, exonic, 1.5, 1, 1,
            "occupied" if count > 1 else "intronless", 1, "pair", 1, terminal)


def main():
    """Regenerate for the pinned donor plus current HeLa gene registry."""
    import argparse
    from . import expression, metabolism, nuclear_rna
    from .unified import Unified

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help=SOURCE_URL)
    parser.add_argument("--gencode-attrs", type=Path, help="UCSC wgEncodeGencodeAttrsV29.txt.gz")
    parser.add_argument("--gencode-comp", type=Path, help="UCSC wgEncodeGencodeCompV29.txt.gz")
    parser.add_argument("--output", type=Path, default=TABLE)
    args = parser.parse_args()
    selected = set(expression.GENES) | set(dict(metabolism.EXTENDED)) | set(dict(Unified().extras()))
    selected.difference_update(nuclear_rna.LOCI, nuclear_rna.EXTRA_LOCI, {"QTRT1", "QTRT2"})
    pairs = ((gene, length) for gene, length in frozen_gene_lengths().items() if gene in selected)
    count = generate(args.source, pairs, args.output, gencode_attrs=args.gencode_attrs,
                     gencode_comp=args.gencode_comp)
    print(f"{count} additional RefSeq or GENCODE profiles from {len(selected)} candidates")


if __name__ == "__main__":
    main()
