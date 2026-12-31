"""Build reviewed human UniProtKB processing and modification worklists.

The pinned input is a projection of UniProtKB 2026_04 without protein sequences.
See docs/human-work/modifications.md for the stream query and coverage limits.
"""

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re

OUTPUT = Path(__file__).resolve().parents[1] / "docs/human-work"
# Decompressed response. A gzip timestamp or a different compressor may vary.
SHA256 = "ff0e13945d24f35fae97054e30642ae0123718ae3c258486ad4e02aa8b3389fe"
TYPES = (
    "Initiator methionine", "Signal", "Transit peptide", "Propeptide", "Chain",
    "Peptide", "Non-standard residue", "Modified residue", "Lipidation",
    "Glycosylation", "Disulfide bond", "Cross-link",
)
FIELDS = (
    "work_id", "accession", "entry_version", "sequence_version", "isoform", "type",
    "start1", "start_modifier", "end1", "end_modifier", "feature_id", "annotation",
    "qualifiers", "evidence_count",
)
EVIDENCE = ("work_id", "ordinal", "eco", "source", "reference", "reference_status")
PROTEINS = ("accession", "entry_version", "sequence_version", "retained", "omitted", *TYPES)

# Scope the primary protein label and each annotation independently. Secondary names
# are not used to veto unrelated native human annotations. Never export free prose.
EXTERNAL = re.compile(
    r"\b(?:microb\w*|infect\w*|bacteri\w*|parasiti\w*|protozo\w*|fung\w*|"
    r"non[- ]?human|vir(?:us|al|ion|oid)\w*|pathogen\w*|prion\w*|toxins?|"
    r"vaccine\w*|HIV\d*|HPV\d*|HBV|HCV|HSV\d*|EBV|SARS\w*|COVID\w*|"
    r"HTLV\d*|herpes\w*|influenza\w*|hepatitis|epstein|lipopolysaccharide|"
    r"mouse|mice|murine|rat|rabbit|bovine|porcine|yeast|xenopus|drosophila|avian)\b|"
    r"\w*(?:virus|viral|bacterium|toxin)\w*", re.I,
)
OUT_OF_SCOPE = re.compile(
    r"\b(?:recombinant|synthetic|variant\w*|mutat\w*|mutagen\w*|mutants?|"
    r"therap\w*|drug\w*|antibiotic\w*|adduct\w*|treat\w*|administration)\b|"
    r"isonicotinyl", re.I,
)
QUALIFIERS = (
    "alternate", "partial", "atypical", "transient", "reversible", "redox-active",
    "interchain", "intrachain", "in vitro", "in vivo", "not cleaved", "removed",
)
PROCESSING = {
    "Removed in mature form", "Activation peptide", "C-terminal propeptide",
    "N-terminal propeptide", "Connecting peptide", "Removed in the mature form",
}


def labels(kind, description):
    """Preserve chemical labels, selected processing notes and conditionality."""
    label = ""
    if kind in {"Non-standard residue", "Modified residue", "Glycosylation", "Lipidation"}:
        label = description.partition(";")[0]
    elif kind == "Cross-link":
        # The chemistry and a named modifier can be distinct from the linked residue.
        label = description.partition(" (interchain")[0].partition(";")[0]
        donor = re.search(r"interchain with G-Cter in ([^;)]+)", description)
        if donor and re.fullmatch(r"[A-Za-z0-9, /]+", donor[1]):
            label += " (interchain with G-Cter in " + donor[1] + ")"
    elif kind in {"Signal", "Transit peptide", "Initiator methionine"}:
        label = description
    elif kind == "Propeptide" and (description in PROCESSING or re.fullmatch(
            r"Or [0-9]+(?: \(in a minor form\))?", description)):
        label = description
    elif kind == "Disulfide bond":
        alternative = re.search(r"\bor C-[0-9]+ with C-[0-9]+\b", description, re.I)
        if alternative:
            label = alternative[0]

    flags = [term for term in QUALIFIERS if term in description.lower()]
    if re.search(r"\bor\b", description, re.I):
        flags.append("alternative reported")
    return label, ";".join(flags)


@contextmanager
def table(suffix, header):
    path = OUTPUT / f"modifications{suffix}.tsv.gz"
    with path.open("wb") as raw, gzip.GzipFile(
        fileobj=raw, filename="", mode="wb", mtime=0, compresslevel=6
    ) as stream, io.TextIOWrapper(stream, encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        yield writer


def positions(location, accession):
    # UniProt's location.sequence is an isoform identifier, never a residue string here.
    isoform = location.get("sequence", "")
    if isoform and not re.fullmatch(re.escape(accession) + r"-\d+", isoform):
        raise ValueError(f"Unexpected isoform for {accession}")
    start, end = location["start"], location["end"]
    return isoform, (start["value"], start["modifier"], end["value"], end["modifier"])


def evidence_rows(key, records, proteins):
    for i, evidence in enumerate(records, 1):
        code = evidence["evidenceCode"]
        source = evidence.get("source", "")
        ref = evidence.get("id", "")
        status = "provided" if ref else "unspecified"
        if source == "UniProtKB" and ref not in proteins:
            ref, status = "", "outside_reviewed_human_set"
        yield key, i, code, source, ref, status


def build(path):
    with gzip.open(path, "rb") as raw:
        content = raw.read()
    if hashlib.sha256(content).hexdigest() != SHA256:
        raise ValueError("Expected the pinned UniProtKB 2026_04 human feature stream")
    entries = json.loads(content)["results"]
    with gzip.open(OUTPUT / "proteins.tsv.gz", "rt", encoding="utf-8") as source:
        proteins = {r["accession"]: r["name"].partition(" (")[0]
                    for r in csv.DictReader(source, delimiter="\t")}
    if len(entries) != len(proteins) or {e["primaryAccession"] for e in entries} != proteins.keys():
        raise ValueError("Reconcile the release with proteins.tsv.gz before projecting features")

    stats, accessions = defaultdict(Counter), defaultdict(set)
    with (table("", FIELDS) as work, table("-evidence", EVIDENCE) as evidence,
          table("-proteins", PROTEINS) as index):
        for entry in sorted(entries, key=lambda e: e["primaryAccession"]):
            acc, audit = entry["primaryAccession"], entry["entryAudit"]
            version = audit["entryVersion"]
            identity = (acc, version, audit["sequenceVersion"])
            counts = Counter()
            skip = EXTERNAL.search(proteins[acc])
            for number, feature in enumerate(entry["features"], 1):
                kind, note = feature["type"], feature["description"]
                if kind not in TYPES:
                    raise ValueError(f"Unrecognized feature class {kind}")
                if skip or EXTERNAL.search(note) or OUT_OF_SCOPE.search(note):
                    stats[kind]["omitted"] += 1
                    continue
                key = f"{acc}.{version}.{number}"
                isoform, coords = positions(feature["location"], acc)
                records = feature.get("evidences", [])
                work.writerow((key, *identity, isoform, kind, *coords, feature.get("featureId", ""),
                               *labels(kind, note), len(records)))
                evidence.writerows(evidence_rows(key, records, proteins))
                counts[kind] += 1
                accessions[kind].add(acc)
                stats[kind]["retained"] += 1
                stats[kind]["isoform"] += bool(isoform)
                stats[kind]["nonexact"] += coords[1] != "EXACT" or coords[3] != "EXACT"
                stats[kind]["with_evidence"] += bool(records)
                stats[kind]["evidence_records"] += len(records)
            total = sum(counts.values())
            index.writerow((*identity, total, len(entry["features"]) - total, *(counts[k] for k in TYPES)))

    fields = ("retained", "omitted", "isoform", "nonexact", "with_evidence", "evidence_records")
    with (OUTPUT / "modifications-index.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("type", "accessions", *fields))
        for kind in TYPES:
            writer.writerow((kind, len(accessions[kind]), *(stats[kind][k] for k in fields)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("features", type=Path)
    build(cli.parse_args().features)
