"""Index the full human-symbol CollecTRI2 v1 and human TRRUST v2 downloads.

Supply a directory containing the three pinned files in docs/human-work/regulation.md.
Keep each data product separate, including summaries. No model or cell filter is used.
"""

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
from pathlib import Path

OUTPUT = Path(__file__).resolve().parents[1] / "docs/human-work"
SHA256 = {
    "CollecTRI2_regulome.tsv.gz": "50755c7e2ec05fdd32fd82f25940620605e3fd8a023f6afa73df4c2cfe406d2b",
    "CollecTRI2.tsv.gz": "20f0c031c6a4be9a8f173a62b2a6b8787d2e640f49e766292e4f3f1703c8fb76",
    "trrust_rawdata.human.tsv": "9b909319ccc8e36588b5a1bd3640e0dfba03936c6fc154cc4304d742bec11bed",
}
PAIR = ("pair_id", "regulator", "target")
COLLECTRI = PAIR + (
    "regulome_id", "weight", "tf_type", "auto_regulation", "aggregate_line",
    "direction", "weight_alignment", "positive_sources", "negative_sources",
    "unknown_sources", "unsigned_sources", "extri_refs", "extri_signs", "extri_tf_type",
)
TRRUST = PAIR + ("source_line", "regulation", "references", "direction")
DIRECTIONS = ("activation", "repression", "both", "unresolved", "absent")
# Only use explicit direction fields. Some sources report binding without any sign.
SIGN_FIELDS = {
    "ExTRI2": "Sign", "HTRI": None, "TRRUST": "Regulation", "TFactS": "Sign",
    "GOA": "Sign", "IntAct": None, "SIGNOR": "Sign", "CytReg": "Activation/Repression",
    "GEREDB": "Effect", "NTNU Curated": "Sign", "Pavlidis2021": "MoR", "DoRothEA_A": "Effect",
}
POSITIVE = {"UP", "Activation", "positive", "+", "activation", "Stimulate", "+_-"}
NEGATIVE = {"DOWN", "Repression", "negative", "-", "repression", "Inhibit", "+_-"}
UNKNOWN = {"?", "UNKNOWN", "unknown", "Unknown", "not_applicable"}


def pair(regulator, target):
    if not regulator or not target or ":" in regulator + target:
        raise ValueError(f"Ambiguous key for {regulator!r}, {target!r}")
    return f"{regulator}:{target}", regulator, target


def direction(positive, negative):
    if positive and negative:
        return "both"
    if positive:
        return "activation"
    if negative:
        return "repression"
    return "unresolved"


@contextmanager
def table(name, header):
    path = OUTPUT / f"regulation_{name}.tsv.gz"
    with path.open("wb") as raw, gzip.GzipFile(
        fileobj=raw, filename="", mode="wb", mtime=0, compresslevel=6
    ) as stream, io.TextIOWrapper(stream, encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        yield writer


def index(name, counts):
    path = OUTPUT / f"regulation_{name}_index.tsv"
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("regulator", "targets", *DIRECTIONS))
        for regulator, values in sorted(counts.items()):
            writer.writerow((regulator, sum(values.values()), *(values[k] for k in DIRECTIONS)))


def aggregate_rows(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as source:
        next(source)  # generation metadata. Line 2 contains the field names.
        reader = csv.DictReader(source, delimiter="\t", quoting=csv.QUOTE_NONE)
        for number, row in enumerate(reader, start=3):
            yield number, row


def support(row):
    groups = ([], [], [], [])
    for source, field in SIGN_FIELDS.items():
        if not row[f"[{source}] present"]:
            continue
        tokens = set(row[f"[{source}] {field}"].split("|")) if field else {""}
        if tokens - POSITIVE - NEGATIVE - UNKNOWN - {""}:
            raise ValueError(f"Unexpected sign in {source} on {row['#TF:TG']}")
        for names, subset in zip(groups, (POSITIVE, NEGATIVE, UNKNOWN, {""})):
            if tokens & subset:
                names.append(source)
    return tuple(";".join(names) for names in groups)


def collectri2(folder):
    weights = {}
    for _, row in aggregate_rows(folder / "CollecTRI2_regulome.tsv.gz"):
        key = pair(row["source"], row["target"])
        if key in weights:
            raise ValueError(f"Duplicate regulome pair {key[0]}")
        weights[key] = (row["#ID"], row["weight"], row["TF Type"], row["Auto-regulation"])

    counts = defaultdict(Counter)
    with table("collectri2", COLLECTRI) as output:
        for number, row in aggregate_rows(folder / "CollecTRI2.tsv.gz"):
            key = pair(row["Transcription Factor (Associated Gene Name)"],
                       row["Target Gene (Associated Gene Name)"])
            if key[0] != row["#TF:TG"]:
                raise ValueError(f"Unexpected aggregate identifier at line {number}")
            metadata = weights.pop(key)  # unique in both pinned files
            positive, negative, unknown, unsigned = support(row)
            state = direction(positive, negative)
            if state in ("both", "unresolved"):
                alignment = state
            else:
                expected = {"1": "activation", "-1": "repression"}[metadata[1]]
                alignment = "agrees" if state == expected else "opposes"
            refs, signs = row["[ExTRI2] PMID"], row["[ExTRI2] Sign"]
            if len(refs.split("|")) != len(signs.split("|")):
                raise ValueError(f"Unpaired ExTRI2 references on {key[0]}")
            output.writerow((*key, *metadata, number, state, alignment, positive, negative,
                             unknown, unsigned, refs, signs, row["[ExTRI2] Transcription Factor Type"]))
            counts[key[1]][state] += 1

        # Some published weights have no corresponding aggregate record.
        for key, metadata in weights.items():
            output.writerow((*key, *metadata, "", "absent", "absent", "", "", "", "", "", "", ""))
            counts[key[1]]["absent"] += 1
    index("collectri2", counts)


def trrust(folder):
    reactions = defaultdict(list)
    with (folder / "trrust_rawdata.human.tsv").open(encoding="utf-8", newline="") as source:
        reader = csv.reader(source, delimiter="\t", quoting=csv.QUOTE_NONE)
        for number, (regulator, target, mode, refs) in enumerate(reader, start=1):
            reactions[pair(regulator, target)].append((number, mode, refs))

    counts = defaultdict(Counter)
    with table("trrust", TRRUST) as output:
        for key, records in reactions.items():
            modes = {mode for _, mode, _ in records}
            state = direction("Activation" in modes, "Repression" in modes)
            counts[key[1]][state] += 1
            for record in records:
                output.writerow((*key, *record, state))
    index("trrust", counts)


def build(folder):
    for name, digest in SHA256.items():
        if hashlib.sha256((folder / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Expected the pinned release of {name}")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    collectri2(folder)
    trrust(folder)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    build(cli.parse_args().directory)
