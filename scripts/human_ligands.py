"""Human endocrine candidates from two open human gene tables and reviewed UniProtKB.

Python 3.11+. See docs/human-work/ligands.md for attribution and scope.
"""

import argparse
import collections
import csv
import gzip
import hashlib
import io
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "docs" / "human-work"
HORMONES = "41467_2024_46070_MOESM3_ESM.xlsx"
PAIRS = "ncomms8866-s3.xlsx"
LOCAL = {
    "proteins": "4be6c91f180b769fa5e146e0b9f7442ae10d5fa9de44c48c49bf9c83fff795de",
    "hgnc": "e9e43290bf037cd6320b0b654913d2d06679e19b4ac73b852871b25c254b59b4",
    "modifications": "36dccacf009da9b86017fad9e8a8bfaf4af93d4330b8c8b7fe80b21e256732d6",
    "reactome-participants": "5234e7aa8a4fad4c43a996d07ee163382d66d7763bda3ac42ecfc6b3b9d6d972",
}


def local(name):
    with gzip.open(OUT / (name + ".tsv.gz"), "rb") as raw:
        if hashlib.file_digest(raw, "sha256").hexdigest() != LOCAL[name]:
            raise ValueError(f"Expected pinned {name} inventory")
        raw.seek(0)
        with io.TextIOWrapper(raw, encoding="utf-8", newline="") as f:
            yield from csv.DictReader(f, delimiter="\t")


def export(suffix, header, records):
    with (OUT / f"ligands{suffix}.tsv.gz").open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def spreadsheet(path, sheet, columns):
    # Read cached cells only. Inherit shared family fields exclusively within
    # vertical spans explicitly merged in the source workbook.
    with zipfile.ZipFile(path) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        xml = ET.fromstring(z.read(f"xl/worksheets/sheet{sheet}.xml"))
    records = {}
    for row in xml.find("{*}sheetData"):
        data = {}
        for cell in row:
            col = cell.get("r").rstrip("0123456789")
            value = cell.findtext("{*}v", "")
            if col in columns and value:
                if cell.get("t") == "s":
                    value = strings[int(value)]
                data[col] = " ".join(value.split())
        records[int(row.get("r"))] = data
    for merged in xml.findall("{*}mergeCells/{*}mergeCell"):
        m = re.fullmatch(r"([A-Z]+)(\d+):\1(\d+)", merged.get("ref"))
        if m and m[1] in records[int(m[2])]:
            for row in range(int(m[2]) + 1, int(m[3]) + 1):
                records[row][m[1]] = records[int(m[2])][m[1]]
    return records


def join(items):
    return "|".join(sorted(set(items) - {""}))


def options(label):
    # Index each side independently. Do not cross-product two lists of genes.
    label = label.split("*", 1)[0]
    return [part.strip("()").split(" & ") for part in label.split("|")] if label else []


def products(directory, parents):
    features = {(r["accession"], r["feature_id"]): r for r in local("modifications")
                if r["accession"] in parents and r["feature_id"]}
    for source in ("forms_0.tsv", "forms_1.tsv"):
        with (directory / source).open(encoding="utf-8", newline="") as f:
            for record in csv.DictReader(f, delimiter="\t"):
                ac = record["Entry"]
                for kind, tag in (("Chain", "CHAIN"), ("Peptide", "PEPTIDE"), ("Propeptide", "PROPEP")):
                    field = record[kind]
                    if not field:
                        continue
                    for annotation in re.split(r"; (?=" + tag + " )", field):
                        info = dict(re.findall(r'/(\w+)="([^"]*)"', annotation))
                        item = features.get((ac, info["id"]))
                        if item is None:  # Preserve the local processing inventory's scope.
                            continue
                        if (kind, record["Entry version"], record["Sequence version"]) != (
                                item["type"], item["entry_version"], item["sequence_version"]):
                            raise ValueError(f"Different UniProt releases for {ac}")
                        name = "CART protein" if ac == "Q16568" and kind == "Chain" else info.get("note", "")
                        yield (ac, record["Gene Names (primary)"], item["feature_id"], kind, name,
                               item["start1"], item["start_modifier"], item["end1"], item["end_modifier"],
                               item["work_id"], join(parents[ac]))


def build(directory):
    with (OUT / "ligands-sources.tsv").open(encoding="utf-8") as manifest:
        for r in csv.DictReader(manifest, delimiter="\t"):
            with (directory / r["filename"]).open("rb") as raw:
                if hashlib.file_digest(raw, "sha256").hexdigest() != r["sha256"]:
                    raise ValueError(f"Unexpected {r['filename']} content")
    hgnc = {r["symbol"]: r for r in local("hgnc") if r["status"] == "Approved"}
    reviewed = {r["accession"] for r in local("proteins")}
    pairs = spreadsheet(directory / PAIRS, 2, "BDNOP")
    hormones = spreadsheet(directory / HORMONES, 1, "ADEFHJLMO")
    parents = collections.defaultdict(set)
    direct, inclusive = collections.defaultdict(set), collections.defaultdict(set)
    for r in local("reactome-participants"):
        if r["namespace"] == "UniProt":
            inclusive[r["accession"]].add(r["event_id"])
            if r["path_type"] in ("direct", "component"):
                direct[r["accession"]].add(r["event_id"])
    events, possible = collections.defaultdict(set), collections.defaultdict(set)
    main, components, evidence = [], [], []
    for line, source in hormones.items():
        if source.get("E") != "protein":
            continue
        key = f"Liu2024-S1-{line}"
        ligand, target = source["F"], source["H"]
        left, right = options(ligand), options(target)
        if not left:
            status = "unknown_ligand_gene"
        elif not right:
            status = "unknown_receptor"
        elif "*" in target:
            status = "provisional_receptor"
        else:
            status = "listed"
        sides = {}
        for side, groups in (("ligand", left), ("receptor", right)):
            sides[side] = {symbol for group in groups for symbol in group}
            for option, group in enumerate(groups, 1):
                for position, symbol in enumerate(group, 1):
                    record = hgnc[symbol]
                    accessions = set(record["uniprot_ids"].split("|")) & reviewed
                    components.append((key, side, option, position, len(group), symbol, record["hgnc_id"],
                                       record["genes_by_hgnc"], join(accessions)))
                    for ac in accessions:
                        events[symbol].update(direct[ac])
                        possible[symbol].update(inclusive[ac])
                        if side == "ligand":
                            parents[ac].add(key)

        # Require a pre-existing directed pair, never inferred just from a
        # source row containing alternatives. A subunit hit stays a subunit hit.
        n_pairs = 0
        for row, pair in pairs.items():
            if pair.get("B") not in sides["ligand"] or pair.get("D") not in sides["receptor"]:
                continue
            context = "group_member" if len(left) > 1 or "&" in ligand + target else "gene_pair"
            # Co-participation is a navigation hint. Set membership may
            # even place the two accessions in mutually exclusive options.
            a, b = pair["B"], pair["D"]
            shared = events[a] & events[b]
            conditional = (possible[a] & possible[b]) - shared
            evidence.append((key, row, a, b, context, pair["O"], pair["P"], pair.get("N", ""),
                             len(shared), join(shared), len(conditional), join(conditional)))
            n_pairs += 1
        references = join(doi.rstrip(".") for doi in re.findall(r"10\.\d{4,9}/[^\s,;]+", source["O"]))
        label = "CART" if ligand == "CARTPT" else source["D"]
        main.append((key, line, source["A"], 9606, label, ligand, target, status, len(left), len(right),
                     source.get("J", ""), source.get("L", ""), source.get("M", ""), references, n_pairs))

    export("", "record_id source_row group_number taxon hormone ligand_label receptor_label status "
           "n_ligand_options n_receptor_options multisite_maturation secretion_sites target_tissues "
           "group_dois n_gene_pair_matches", main)
    export("-components", "record_id side option position group_size symbol hgnc_id gene_ids accessions",
           components)
    export("-evidence", "record_id all_pairs_row ligand_symbol receptor_symbol scope pair_source "
           "pair_evidence pmid_manual n_shared_events shared_events n_possible_only_events "
           "possible_only_events", evidence)
    export("-products", "accession symbol feature_id type product_label start1 start_modifier end1 "
           "end_modifier work_id precursor_records", products(directory, parents))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    build(parser.parse_args().source_dir)
