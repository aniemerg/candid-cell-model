"""Extract human MANE Select codon counts; never write nucleotide sequences.

Run with --fetch to retrieve the three public files, or provide their gzip paths.
Only exact accession-to-RefSeq cross-references and equal frozen protein lengths
enter the primary estimate. Symbol/length matches are a separate sensitivity.
"""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import re
import subprocess
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path

HERE = Path(__file__).resolve().parent
HELA = HERE.parents[1]
URLS = {
    "mapping": "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/by_organism/HUMAN_9606_idmapping_selected.tab.gz",
    "canonical": "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29",
    "summary": "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz",
    "genbank": "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.refseq_rna.gbff.gz",
}
CODONS = ("AAC", "AAU", "GAC", "GAU", "CAC", "CAU", "UAC", "UAU")
DNA = tuple(c.replace("U", "T") for c in CODONS)
TARGETS = {
    "QTRT1": {"QTRT1"}, "QTRT2": {"QTRT2"}, "SLC35F2": {"SLC35F2"},
    "QNG1": {"QNG1", "C9ORF64"}, "SLC2A1": {"SLC2A1"}, "LDHA": {"LDHA"},
    "QTMAN": {"QTMAN", "GTDC1"}, "QTGAL": {"QTGAL", "B3GNTL1"},
    "HK1": {"HK1"}, "HK2": {"HK2"}, "HK3": {"HK3"},
    "GCK": {"GCK", "HK4"}, "HKDC1": {"HKDC1"},
}
# NCBI standard code, codons ordered with T,C,A,G at each position.
CODE = dict(zip(map("".join, itertools.product("TCAG", repeat=3)),
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


class HashReader:
    def __init__(self, source):
        self.source = source
        self.digest = hashlib.sha256()

    def read(self, size=-1):
        data = self.source.read(size)
        self.digest.update(data)
        return data


@contextmanager
def open_source(name, local, hashes):
    proc = None
    if local:
        source = open(local, "rb")
    else:
        proc = subprocess.Popen(
            ["curl", "--fail", "--silent", "--show-error", "--location",
             "--retry", "2", "--max-time", "1200", URLS[name]],
            stdout=subprocess.PIPE)
        source = proc.stdout
    reader = HashReader(source)
    try:
        with gzip.GzipFile(fileobj=reader) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8") as text:
                yield text
        hashes[name] = reader.digest.hexdigest()
    finally:
        source.close()
        if proc and proc.wait() != 0:
            raise RuntimeError(f"Download failed for {name}")


def records(stream):
    buf = []
    for line in stream:
        if line.startswith("//"):
            yield "".join(buf)
            buf = []
        else:
            buf.append(line)
    if any(line.strip() for line in buf):
        raise ValueError("Incomplete GenBank record")


def genes(value):
    return {s.strip().upper() for s in value.split(";") if s.strip()}


def load_frozen():
    with gzip.open(HELA / "frozen/abundance/copies.csv.gz", "rt", newline="") as f:
        rows = {r["accession"]: r for r in csv.DictReader(f)}
    with gzip.open(HELA / "frozen/turnover/maintenance.csv.gz", "rt", newline="") as f:
        for r in csv.DictReader(f):
            if r["accession"] in rows:
                rows[r["accession"]]["synthesis_chains_h"] = r["synthesis_chains_h"]
    if any("synthesis_chains_h" not in r for r in rows.values()):
        raise ValueError("Missing frozen synthesis rows")
    return rows


def extract_record(record):
    version = re.search(r"^VERSION\s+(\S+)", record, re.M)
    cds = re.search(r"^     CDS\s+(\d+)\.\.(\d+)[ \t]*\n(.*?)(?=^     \S|^ORIGIN|\Z)",
                    record, re.M | re.S)
    origin = re.search(r"^ORIGIN[^\n]*\n(.*)", record, re.M | re.S)
    if not version or not cds or not origin:
        return None
    qualifiers = cds.group(3)
    protein = re.search(r'/protein_id="([^"]+)"', qualifiers)
    translation = re.search(r'/translation="([A-Z*\s]+)"', qualifiers)
    if not protein or not translation or "/transl_except=" in qualifiers:
        return None
    if re.search(r"/codon_start=[^1\s]", qualifiers):
        return None
    if re.search(r"/transl_table=[^1\s]", qualifiers):
        return None
    seq = "".join(re.findall(r"[acgtun]+", origin.group(1).lower())).upper().replace("U", "T")
    start, end = map(int, cds.group(1, 2))
    coding = seq[start - 1:end]
    if len(coding) != end - start + 1 or len(coding) % 3 or coding[:3] != "ATG":
        return None
    triplets = [coding[i:i + 3] for i in range(0, len(coding), 3)]
    if any(c not in CODE for c in triplets) or CODE[triplets[-1]] != "*":
        return None
    amino = "".join(CODE[c] for c in triplets[:-1])
    if "*" in amino or amino != "".join(translation.group(1).split()).rstrip("*"):
        return None
    counts = Counter(triplets[:-1])
    return version.group(1), protein.group(1), len(amino), len(coding), [counts[c] for c in DNA], amino


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    for name in URLS:
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    if not args.fetch and not all(getattr(args, name) for name in URLS):
        parser.error("Supply all four gzip files or --fetch")
    frozen = load_frozen()
    symbols = defaultdict(set)
    for accession, row in frozen.items():
        for symbol in genes(row["gene"]) | genes(row["gene_in_S3"]):
            symbols[symbol].add(accession)
    ref_to_acc = defaultdict(set)
    hashes = {}
    canonical = {}
    with open_source("canonical", args.canonical, hashes) as stream:
        accession, seq = None, []
        for line in stream:
            if line.startswith(">"):
                if accession in frozen:
                    canonical[accession] = "".join(seq)
                match = re.match(r">(?:sp|tr)\|([^|]+)\|", line)
                accession = match.group(1) if match else None
                seq = []
            elif accession in frozen:
                seq.append(line.strip())
        if accession in frozen:
            canonical[accession] = "".join(seq)
    with open_source("mapping", args.mapping, hashes) as stream:
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if len(fields) > 3 and fields[0] in frozen:
                for ref in re.findall(r"\b(?:NP|XP)_\d+\.\d+\b", fields[3]):
                    ref_to_acc[ref].add(fields[0])
    by_transcript = {}
    with open_source("summary", args.summary, hashes) as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["MANE_status"] == "MANE Select":
                by_transcript[row["RefSeq_nuc"]] = row
    candidates = defaultdict(list)
    seen = Counter()
    target_mane = []
    with open_source("genbank", args.genbank, hashes) as stream:
        for record in records(stream):
            match = re.search(r"^VERSION\s+(\S+)", record, re.M)
            if not match or match.group(1) not in by_transcript:
                continue
            transcript = match.group(1)
            summary = by_transcript[transcript]
            ref = summary["RefSeq_prot"]
            exact = ref_to_acc.get(ref, set())
            fallback = symbols.get(summary["symbol"].upper(), set()) - exact
            if not exact and not fallback and not any(
                    summary["symbol"].upper() in aliases for aliases in TARGETS.values()):
                continue
            seen["candidate_transcripts"] += 1
            extracted = extract_record(record)
            for target, aliases in TARGETS.items():
                if summary["symbol"].upper() in aliases and extracted and extracted[1] == ref:
                    _, _, length, nt, counts, _ = extracted
                    target_mane.append(dict(target=target, mane_symbol=summary["symbol"],
                        mane_transcript=transcript, refseq_protein=ref,
                        translated_aa=length, cds_nt_including_stop=nt,
                        **dict(zip(CODONS, counts))))
            for accession in exact | fallback:
                if not extracted or extracted[1] != ref:
                    seen["invalid_cds_candidate"] += 1
                    continue
                _, _, length, nt, counts, amino = extracted
                if int(frozen[accession]["aa"]) != length:
                    seen["length_mismatch_candidate"] += 1
                    continue
                mode = "refseq_exact" if accession in exact else "symbol_length"
                identity = ("unavailable" if accession not in canonical else
                            "yes" if canonical[accession] == amino else "no")
                candidates[accession].append((mode, transcript, ref, summary["symbol"],
                                             nt, length, counts, identity))
    fields = ["accession", "gene", "frozen_aa", "input_copies", "synthesis_chains_h",
              "mapping", "canonical_identity", "mane_transcript", "refseq_protein", "mane_symbol",
              "cds_nt_including_stop", "translated_aa", *CODONS]
    result = []
    for accession, row in sorted(frozen.items()):
        options = candidates.get(accession, [])
        strict = [o for o in options if o[0] == "refseq_exact"]
        preferred = strict or options
        selected = preferred[0] if len(preferred) == 1 else None
        out = {"accession": accession, "gene": row["gene"], "frozen_aa": row["aa"],
               "input_copies": row["input_copies"],
               "synthesis_chains_h": row["synthesis_chains_h"],
               "mapping": "ambiguous" if preferred else "unmapped"}
        if selected:
            mode, transcript, ref, symbol, nt, length, counts, identity = selected
            out.update(mapping=mode, canonical_identity=identity, mane_transcript=transcript, refseq_protein=ref,
                       mane_symbol=symbol, cds_nt_including_stop=nt, translated_aa=length)
            out.update(zip(CODONS, counts))
        result.append(out)
    # Stable gzip header and order make repeat extraction comparable.
    with open(HERE / "counts.csv.gz", "wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fields)
                writer.writeheader()
                writer.writerows(result)
    (HERE / "sources.json").write_text(json.dumps(
        {"urls": URLS, "compressed_sha256": hashes, "mane_release": "1.5",
         "mapping_last_modified_observed": "2026-11-04 18:00 UTC",
         "mapping_counts": dict(Counter(r["mapping"] for r in result)),
         "scan_counts": dict(seen)}, indent=2) + "\n")
    write_table("target_mane.csv", target_mane)
    target_rows = []
    for target, aliases in TARGETS.items():
        found = [r for r in result if genes(r["gene"]) & aliases]
        for row in found or [None]:
            if row is None:
                target_rows.append({"target": target, "mapping": "absent_from_frozen"})
                continue
            out = {"target": target, **row}
            if row["mapping"] in {"refseq_exact", "symbol_length"}:
                for codon in CODONS:
                    out[codon + "_fraction"] = int(row[codon]) / int(row["translated_aa"])
                    out[codon + "_synthesis_h"] = float(row["synthesis_chains_h"]) * int(row[codon])
            target_rows.append(out)
    write_table("targets.csv", target_rows)
    summarize(result)


def write_table(name, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with (HERE / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fields)
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows):
    settings = json.loads((HELA / "frozen/turnover/settings.json").read_text())
    # The frozen model treats unassigned protein as 25 pg, 110 Da/residue.
    dalton_per_pg = 6.02214076e23 * 1e-12
    unknown_residues_h = 25 * dalton_per_pg / 110 * (
        settings["prior"]["typical"] + settings["growth_h_inv"])
    cytosolic = [r for r in rows if not any(s.startswith("MT-") for s in genes(r["gene"]))]
    def weight(r):
        return float(r["synthesis_chains_h"]) * int(r["frozen_aa"])
    total = sum(map(weight, cytosolic))
    summary = []
    for label, modes, require_identity in (
            ("canonical_identity", {"refseq_exact"}, True),
            ("strict", {"refseq_exact"}, False),
            ("expanded", {"refseq_exact", "symbol_length"}, False)):
        matched = [r for r in cytosolic if r["mapping"] in modes and
                   (not require_identity or r.get("canonical_identity") == "yes")]
        matched_weight = sum(map(weight, matched))
        total_with_unknown = total + unknown_residues_h
        for codon in CODONS:
            weighted = sum(float(r["synthesis_chains_h"]) * int(r[codon]) for r in matched)
            summary.append({"mapping_set": label, "codon": codon,
                "matched_chains": len(matched), "assigned_cytosolic_residues_h": total,
                "matched_residues_h": matched_weight, "matched_fraction_assigned": matched_weight / total,
                "unassigned_residues_h_assumed": unknown_residues_h,
                "weighted_codon_h": weighted, "fraction_matched": weighted / matched_weight,
                "whole_cell_lower": weighted / total_with_unknown,
                "whole_cell_upper": (weighted + total_with_unknown - matched_weight) / total_with_unknown})
    with (HERE / "fractions.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, summary[0].keys())
        writer.writeheader()
        writer.writerows(summary)


if __name__ == "__main__":
    main()
