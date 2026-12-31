"""Rebuild the human gene and transcript inventory from the GENCODE 50 PRI GTF.

Only annotation is needed. See docs/human-work/genome.md for source and units.
"""

import argparse
from collections import Counter
from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re

OUTPUT = Path(__file__).resolve().parents[1] / "docs/human-work"
# https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.primary_assembly.annotation.gtf.gz
SOURCE_SHA256 = "89bbad69a8c89fee5fadec0a2f14a098752d27a4ef7f24e4de9bac681e1b18f4"
GENES = ("gene_id", "gene_stable_id", "gene_version", "symbol", "gene_type",
         "hgnc_id", "chrom", "strand", "start0", "end0", "span_5p0",
         "n_transcripts", "n_starts")
TRANSCRIPTS = ("transcript_id", "transcript_stable_id", "transcript_version",
               "gene_id", "symbol", "transcript_type", "chrom", "strand",
               "start0", "end0", "tss0", "start_id", "transcript_name",
               "protein_id", "mRNA_start_NF")
ATTR = re.compile(r'(\w+) "([^"]*)";')


def identity(full_id):
    # Preserve the exact versioned identifier and any pseudoautosomal suffix.
    stem, tail = full_id.rsplit(".", 1)
    version, sep, suffix = tail.partition("_")
    return full_id, stem + sep + suffix, int(version)


@contextmanager
def compressed_table(path, columns):
    # Pin the timestamp and omit the local filename from the gzip header.
    with path.open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        yield writer


def features(path):
    with gzip.open(path, "rt", encoding="utf-8") as gtf:
        for line in gtf:
            if line.startswith("#"):
                continue
            chrom, _, kind, rest = line.split("\t", 3)
            if kind not in {"gene", "transcript"}:
                continue
            left, right, _, strand, _, attributes = rest.split("\t", 5)
            start, end = int(left) - 1, int(right)
            if strand not in ("+", "-") or not 0 <= start < end:
                raise ValueError(f"Unsupported {kind} interval on {chrom}")
            five_prime = start if strand == "+" else end - 1
            # A tag is repeatable. Check the original list, not just its final tag.
            nf = int('tag "mRNA_start_NF";' in attributes)
            yield kind, dict(ATTR.findall(attributes)), (chrom, strand, start, end, five_prime), nf


def build(path):
    digest = hashlib.sha256()
    with path.open("rb") as raw:
        for chunk in iter(lambda: raw.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != SOURCE_SHA256:
        raise ValueError("Expected GENCODE 50 GRCh38.p14 comprehensive primary assembly GTF")

    OUTPUT.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    with (compressed_table(OUTPUT / "genes.tsv.gz", GENES) as genes,
          compressed_table(OUTPUT / "transcripts.tsv.gz", TRANSCRIPTS) as transcripts):
        # The pinned GTF groups transcripts beneath their parent gene. Keep its order.
        gene = None
        for kind, a, location, nf in features(path):
            counts[kind, a[kind + "_type"]] += 1
            if kind == "gene":
                if gene is not None:
                    genes.writerow((*gene, count, len(starts)))
                gene = (*identity(a["gene_id"]), a["gene_name"], a["gene_type"],
                        a.get("hgnc_id", ""), *location)
                starts, count = set(), 0
                continue
            if gene is None or a["gene_id"] != gene[0]:
                raise ValueError(f"Unexpected parent of {a['transcript_id']}")
            chrom, strand, _, _, tss = location
            start_id = f"hg38:{chrom}:{strand}:{tss}"
            starts.add(start_id)
            count += 1
            transcripts.writerow((*identity(a["transcript_id"]), a["gene_id"],
                                  a["gene_name"], a["transcript_type"], *location,
                                  start_id, a["transcript_name"], a.get("protein_id", ""), nf))
        if gene is not None:
            genes.writerow((*gene, count, len(starts)))

    with (OUTPUT / "genome-biotypes.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(("feature", "biotype", "records"))
        for (kind, biotype), count in sorted(counts.items()):
            writer.writerow((kind, biotype, count))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("annotation", type=Path)
    build(cli.parse_args().annotation)
