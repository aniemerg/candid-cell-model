"""FANTOM5 human CAGE library metadata. Python 3.11+, see docs/human-work/cage-samples.md."""

import argparse
import csv
import gzip
import hashlib
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from typing import NamedTuple
from urllib.parse import unquote

OUT = Path(__file__).resolve().parents[1] / "docs" / "human-work"
CLASSES = {
    "primary cells": "primary_cell", "tissues": "tissue", "cell lines": "cell_line",
    "time courses": "time_course", "fractionations and perturbations": "fractionation_or_perturbation",
}
# General classes shared across many FF samples. Keep their IDs but do not
# count them as competing specific group assignments.
GENERAL = {"FF:0000002", "FF:0000004", "FF:0000210", "FF:0000998"}
# Conservative exclusions specific to this release. A remaining library has
# no such flag in the checked annotations. This cannot establish native state.
CONTEXT = re.compile(
    r"treat|stimulat|activat|differenti|induced|condition|expanded|cultured|infect|diseas|abnorm|"
    r"tumor|syndrome|cancer|control|transformed|patient|transfect|loaded|asthm|periodontitis|"
    r"atrophy|warburg|dystrophia|universal|derived endothelial|monocyte.*derived|polarized",
    re.I,
)


def sources(folder):
    paths = {}
    with (OUT / "cage-samples-sources.tsv").open(encoding="utf-8") as manifest:
        for row in csv.DictReader(manifest, delimiter="\t"):
            path = folder / row["url"].rsplit("/", 1)[-1]
            with path.open("rb") as source:
                if hashlib.file_digest(source, "sha256").hexdigest() != row["sha256"]:
                    raise ValueError(f"Expected pinned file {path.name}")
            paths[row["role"]] = path
    return paths


def metadata(path):
    # Read the source ID, FF ID, description, category, species and cell type.
    with zipfile.ZipFile(path) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    records = {}
    for row in sheet.find("{*}sheetData")[1:]:
        record = {}
        for cell in row:
            col = cell.get("r").rstrip("0123456789")
            v = cell.findtext("{*}v", "")
            if col in {"A", "B", "C", "E", "F", "L"} and v:
                record[col] = strings[int(v)] if cell.get("t") == "s" else v
        key = record["A"]
        if key in records or record["F"] != "Human (Homo sapiens)":
            raise ValueError(f"Non-unique or nonhuman source {key}")
        records[key] = record
    return records


class Term(NamedTuple):
    name: str
    groups: set[str]
    origins: set[str]


def ontology(path):
    terms = {}
    for block in path.read_text(encoding="utf-8").split("[Term]\n")[1:]:
        data = block.split("\n\n", 1)[0]
        key = re.search(r"^id: (\S+)", data)[1]
        name = re.search(r"^name: (.+)$", data, re.M)[1]
        groups = set(re.findall(r"^is_a: (FF:\d+)\b", data, re.M))
        origins = set(re.findall(r"^relationship: derives_from ((?:CL|UBERON):\d+)\b", data, re.M))
        terms[key] = Term(name, groups, origins)
    return terms


def classify(record, terms, title):
    category = CLASSES.get(record.get("E"), "unknown")
    if category not in ("primary_cell", "tissue"):
        return category, 0, "", "", "outside_scope" if category != "unknown" else "unknown"
    ff = record.get("B")
    if ff not in terms or not record.get("C"):
        return category, 0, "", "", "unknown"
    term = terms[ff]
    names = [record["C"], title, term.name, *(terms[t].name for t in term.groups)]
    if any(CONTEXT.search(name) for name in names):
        return category, 0, "", "", "context_excluded"
    if category == "primary_cell" and record.get("L") in {"CELL MIXTURE - tissue sample", "unclassifiable"}:
        return category, 0, "", "", "ambiguous_cell_type"
    specific = term.groups - GENERAL
    if len(specific) > 1:
        return category, 0, "", "", "multiple_groups"

    # An FF sample, its direct FF parents and explicit origins only. Keep
    # general FF classes but omit their generic tissue and cell relations.
    ids = {ff} | term.groups | term.origins
    for group in specific:
        ids.update(terms[group].origins)
    label = re.split(r",\s*(?:pool|donor|biol_)", record["C"], maxsplit=1, flags=re.I)[0].strip()
    return category, 1, label, "|".join(sorted(ids)), "eligible" if specific else "eligible_broad_group"


def build(folder):
    paths = sources(folder)
    records = metadata(paths["samples"])
    terms = ontology(paths["ontology"])
    with gzip.open(paths["counts"], "rt", encoding="utf-8") as counts:
        header = next(line for line in counts if not line.startswith("#")).rstrip().split("\t")
    rows = []
    libraries = set()
    for index, column in enumerate(header[1:], 1):
        title, library, sample = re.fullmatch(
            r"counts\.(.+)\.(CNhs\d+)\.(\d+-\d+[A-Z]\d+)\.hg38\.nobarcode", column
        ).groups()
        if library in libraries:
            raise ValueError(f"Repeated library {library}")
        libraries.add(library)
        rows.append((index, library, sample, *classify(records.get(sample, {}), terms, unquote(title))))
    with (OUT / "cage-samples.tsv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("column_index", "library_id", "sample_id", "sample_class", "selected",
                         "sample_label", "ontology_ids", "status"))
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    build(parser.parse_args().source_dir)
