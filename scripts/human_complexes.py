"""Build human Complex Portal inventories from the public 2026-11-20 PSI-MI archives.

Python 3.11+. See docs/human-work/complexes.md for scope, credits and rebuild.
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
SOURCE = "https://ftp.ebi.ac.uk/pub/databases/intact/complex/2026-11-20/"
FILES = {
    "human.zip": "8d5ad02dc947017880d6541eb301b83e132bdd3275ecec267b75a7daf84f3173",
    "human_predicted.zip": "370f5ba7596c020f1340566128285d0dc98631fa06e53bf4a67f8fcaee4a72bf",
    "released_complexes.txt": "129dfd7a41f2cb526361739ee706a7b41d4b73a33c698fc793ff4ab602bea119",
}
# Uncompressed TSVs from the same human-work inventory.
LOCAL = {
    "proteins": "4be6c91f180b769fa5e146e0b9f7442ae10d5fa9de44c48c49bf9c83fff795de",
    "hgnc": "e9e43290bf037cd6320b0b654913d2d06679e19b4ac73b852871b25c254b59b4",
    "go-terms": "b0016796652d00bd4a0d0a526544933cf27e1669307e984e89b8efbdc0455a98",
    "reactome-forms": "c896220864c1fe18d48297243dd6eae08774f02f724ede33136748123ede5437",
    "modifications": "36dccacf009da9b86017fad9e8a8bfaf4af93d4330b8c8b7fe80b21e256732d6",
}
OMIT = re.compile(
    r"viral|virus|virion|infect|bacteri|pathogen|vaccine|parasite|fungal|antibiotic|tox(in|ic)|"
    r"lipopolysaccharide|peptidoglycan|exogenous|symbiont|prokary|host cell|yeast|"
    r"microb|drug|therap|agonist|pharmac|antibody|xenobiot|diseas|cancer|syndrome|mutant|mutation|"
    r"\b(?:HIV|HCV|EBV|HCMV|HSV|HBV|SARS|COVID|HPV|MERS|CMV|influenza)\b", re.I)


def local(name):
    with gzip.open(OUT / (name + ".tsv.gz"), "rb") as raw:
        if hashlib.file_digest(raw, "sha256").hexdigest() != LOCAL[name]:
            raise ValueError(f"Unexpected {name} inventory")
        raw.seek(0)
        with io.TextIOWrapper(raw, encoding="utf-8", newline="") as text:
            yield from csv.DictReader(text, delimiter="\t")


def export(name, header, records):
    with (OUT / f"complexes{name}.tsv.gz").open("wb") as raw, gzip.GzipFile(
        filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6
    ) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def join(items):
    return "|".join(sorted(set(items) - {""}))


def mappings():
    # Store independent lookup lists. A parent accession cannot select a proteoform.
    lookups = {}
    for r in local("proteins"):
        hgnc = join(r["hgnc"].split(";"))
        lookups[r["accession"]] = r["symbol"], hgnc, r["genes_by_hgnc"]
    rnas = collections.defaultdict(list)
    for r in local("hgnc"):
        if r["rna_central_id"]:
            rnas[r["rna_central_id"] + "_9606"].append(r)
    for key, rows in rnas.items():
        lookups[key] = (join(r["symbol"] for r in rows), join(r["hgnc_id"] for r in rows),
                        join(g for r in rows for g in r["genes_by_hgnc"].split("|")))
    return lookups


def complexes(path):
    # Read local files inside the pinned ZIP without extraction. Keep neither
    # sequence data nor per-interactor experimental or binding-site annotations.
    with zipfile.ZipFile(path) as archive:
        for file in archive.namelist():
            if not file.endswith(".xml"):
                continue
            data = re.sub(b"<sequence>.*?</sequence>", b"", archive.read(file), flags=re.S)
            doc = ET.fromstring(data)
            for tag in doc.iter():
                tag.tag = tag.tag.split("}")[-1]
            yield doc.find("entry")


def complex_id(element):
    ref = element.find("xref/*[@refType='complex-primary']")
    return ref.get("id"), ref.get("version", "")


def identify(element):
    kind = element.findtext("interactorType/names/shortLabel")
    ref = element.find("xref/primaryRef")
    database, member = ref.get("db"), ref.get("id")
    options = tuple(sorted(r.get("id") for r in element.findall("xref/*[@refType='set member']")
                           if r.get("db") == "uniprotkb"))
    return kind, database, member, "", options


def multiplicity(slots):
    # Multiple participant records can describe separate equivalent copies.
    # An absent bound is unknown. Never silently replace a missing value with 1.
    constraints = [a if a == b else a + ".." + b for _, a, b in slots]
    ranks = "|".join(str(i) for i, _, _ in slots)
    if "?" in constraints:
        state, lower, upper = "unknown", "", ""
    else:
        lower = sum(int(a) for _, a, _ in slots)
        upper = sum(int(b) for _, _, b in slots)
        state = "exact" if lower == upper else "range"
    return ranks, "|".join(constraints), state, lower, upper


def unpack(entry, released, go, reactome):
    nodes = {c.get("id"): c for c in entry.findall("interactionList/*")}
    nested = {r.text for r in entry.findall("interactionList/*/participantList/*/interactionRef")}
    root, = nodes.keys() - nested
    ic = nodes[root]
    cx, version = complex_id(ic)
    refs = [(r.get("db"), r.get("refType"), r.get("id")) for r in ic.findall("xref/*")]
    if not any(db == "intact" and relation == "identity" and value in released
               for db, relation, value in refs):
        return
    name = ic.findtext("names/alias[@type='complex recommended name']") or ic.findtext("names/shortLabel")
    if OMIT.search(name) or any(c.find("organism").get("ncbiTaxId") != "9606" for c in nodes.values()):
        return

    identities = {}
    for entity in entry.findall("interactorList/*"):
        identity = identify(entity)
        taxon = entity.find("organism").get("ncbiTaxId")
        chemical = identity[1] == "chebi" and taxon == "-2"
        if not chemical and taxon != "9606":
            return
        if identity[2] == "CHEBI:166824":  # Unspecified antigen origin.
            return
        identities[entity.get("id")] = identity
    for i in nested:
        identities[i] = ("complex", "complex portal", *complex_id(nodes[i]), ())

    parts = collections.defaultdict(list)
    for rank, participant in enumerate(ic.find("participantList"), 1):
        ref = participant.findtext("interactionRef") or participant.findtext("interactorRef")
        role = participant.find("biologicalRole")
        key = (*identities[ref], role.find("xref/primaryRef").get("id"), role.findtext("names/shortLabel"))
        fixed, interval = participant.find("stoichiometry"), participant.find("stoichiometryRange")
        if fixed is not None:
            lower = upper = fixed.get("value")
        elif interval is not None:
            lower, upper = interval.get("minValue"), interval.get("maxValue")
        else:
            lower = upper = "?"
        parts[key].append((rank, lower, upper))

    eco, = [value for db, _, value in refs if db == "evidence ontology"]
    experiment = join(db + ":" + v for db, rel, v in refs if rel == "exp-evidence")
    forms = join(v for db, rel, v in refs if db == "reactome" and rel == "identity" and v in reactome)
    rhea = join(v for db, rel, v in refs if db == "rhea" and rel == "identity")
    annotations = sorted({(rel, v, go[v]) for db, rel, v in refs if db == "go" and v in go})
    models = join(db + ":" + v for db, rel, v in refs if db in ("humap", "music") and rel == "identity")
    info = (name, entry.findtext("source/names/shortLabel"), eco, ic.findtext("evidenceType/names/shortLabel"),
            experiment, forms, rhea, models)
    return cx, version, info, parts, annotations


def build(directory):
    for filename, digest in FILES.items():
        with (directory / filename).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(f"Expected {filename} from {SOURCE}")
    released = set((directory / "released_complexes.txt").read_text().splitlines())
    lookups = mappings()
    features = {r["accession"] + "-" + r["feature_id"]: r["work_id"]
                for r in local("modifications") if r["feature_id"].startswith("PRO_")}
    go = {r["term"]: r["name"] for r in local("go-terms") if not OMIT.search(r["name"])}
    reactome = {r["form_id"] for r in local("reactome-forms") if r["kind"] == "Complex"}
    inventory = {}
    for track, filename in (("curated", "human.zip"), ("predicted", "human_predicted.zip")):
        for entry in complexes(directory / filename):
            result = unpack(entry, released, go, reactome)
            if result is None:
                continue
            cx, version, info, parts, annotations = result
            if cx in inventory:
                raise ValueError(f"Duplicate primary identifier {cx}")
            inventory[cx] = version, track, info, parts, annotations

    # Exclude an entire parent if a referenced subassembly was set aside.
    while True:
        drop = [cx for cx, (_, _, _, parts, _) in inventory.items()
                if any(p[0] == "complex" and p[2] not in inventory for p in parts)]
        if not drop:
            break
        for cx in drop:
            del inventory[cx]

    main, components, options, functions = [], [], [], []
    for cx, (version, track, info, parts, annotations) in sorted(inventory.items()):
        status = set()
        for key, slots in parts.items():
            kind, db, member, subversion, choices, role_id, role = key
            counts = multiplicity(slots)
            status.add(counts[2])
            parent = member.split("-", 1)[0] if kind == "protein" else ""
            mapped = lookups.get(parent or (member if db == "rnacentral" else ""), ("", "", ""))
            components.append((cx, track, member, subversion, db, kind, role_id, role, *counts,
                               len(choices), parent, *mapped, features.get(member, "")))
            for option in choices:
                options.append((cx, member, role_id, option, *lookups.get(option, ("", "", ""))))
        main.append((cx, version, track, *info, len(parts), sum(map(len, parts.values())), join(status)))
        functions.extend((cx, *row) for row in annotations)
    export("", "complex_id version track name source eco evidence experimental_ids reactome_forms "
           "rhea model_ids n_components n_slots count_states", main)
    export("-components", "complex_id track member_id member_version namespace kind role_id role "
           "source_ranks slot_counts count_state min_copies max_copies n_options "
           "uniprot_parent symbol hgnc_ids gene_ids feature_work_id", components)
    export("-options", "complex_id member_id role_id accession symbol hgnc_ids gene_ids", options)
    export("-go", "complex_id relation term name", functions)
    print(f"{len(main)} complexes, {len(components)} component groups, {len(options)} options, "
          f"{len(functions)} GO links")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    build(parser.parse_args().source_dir)
