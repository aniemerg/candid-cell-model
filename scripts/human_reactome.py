"""Rebuild the release-99 human pathway inventory from the Reactome text dump.

Use Python 3.11+. No SQL is executed. Numeric DB_IDs are local to this release.
"""

import argparse
import collections
import csv
import gzip
import hashlib
import io
import re
from pathlib import Path

RELEASE = "99"
SOURCE = f"https://reactome.org/download/{RELEASE}/databases/gk_current.sql.gz"
SHA256 = "2d021f935c3d057ff9f5bca34897f0e6ecfc0b37161d189c30d262f84a9f615e"
HUMAN = "48887"
OUTPUT = Path(__file__).resolve().parents[1] / "docs" / "human-work"

# Only the INSERT ... VALUES form in this exact, hash-pinned dump is read.
# The delimiter after a field is consumed only outside a quoted string.
INSERT = re.compile(rb"INSERT INTO `([^\x60]+)` VALUES ")
FIELD = rb"('(?:[^'\\]++|\\.)*+'|NULL|-?[0-9]+)"
ESCAPES = {"r": "\r", "n": "\n", "t": "\t", "0": "\0", "b": "\b", "Z": "\x1a"}


def decode(field):
    if field == b"NULL":
        return ""
    if not field.startswith(b"'"):
        return field.decode("ascii")
    value = field[1:-1].decode("utf-8")
    return re.sub(r"\\(.)", lambda m: ESCAPES.get(m[1], m[1]), value)


def rows(archive, widths):
    patterns = {
        table: re.compile(rb"\(" + b",".join([FIELD] * size) + rb"\)([,;])")
        for table, size in widths.items()
    }
    with gzip.open(archive, "rb") as stream:
        for line in stream:
            header = INSERT.match(line)
            if not header or (name := header[1].decode("ascii")) not in widths:
                continue
            pos = header.end()
            while True:
                row = patterns[name].match(line, pos)
                if row is None:
                    raise ValueError(f"Unexpected {name} row at byte {pos}")
                *fields, delimiter = row.groups()
                yield name, fields
                pos = row.end()
                if delimiter == b";":
                    if line[pos:].strip():
                        raise ValueError(f"Unexpected data after {name} row")
                    break


def species_filter(archive):
    with archive.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA256:
            raise ValueError(f"Expected Reactome {RELEASE} archive from {SOURCE}")
    human = set()
    species = {}
    releases = []
    for table, raw in rows(archive, {"_Release": 3, "Species": 2, "Event_2_species": 4}):
        if table == "Event_2_species":
            if raw[2] == HUMAN.encode():
                human.add(decode(raw[0]))
        elif table == "Species":
            species[decode(raw[0])] = decode(raw[1])
        else:
            releases.append(tuple(map(decode, raw[1:])))
    if species[HUMAN] != "HSA" or releases != [("2026-12-14", RELEASE)]:
        raise ValueError("Unexpected species or release")
    return human


RELATIONS = ("Pathway_2_hasEvent", "Event_2_disease", "Event_2_inferredFrom",
             "Event_2_relatedSpecies", "Event_2_literatureReference",
             "Pathway_2_compartment", "ReactionlikeEvent_2_compartment")
WIDTHS = {
    **dict.fromkeys(RELATIONS, 4),
    "Event": 13, "Pathway": 9, "ReactionlikeEvent": 7, "LiteratureReference": 9, "ExternalOntology": 5,
}


def read_data(archive, human, form_ids):
    normal, pmids, evidence, kinds, disease_ids = {}, {}, {}, {}, {}
    links = {table: collections.defaultdict(list) for table in RELATIONS}
    for table, raw in rows(archive, WIDTHS):
        key = decode(raw[0])
        if table == "LiteratureReference":
            if pmid := decode(raw[3]):
                pmids[key] = pmid
        elif table == "ExternalOntology":
            if raw[3] == b"1247631" and (term := decode(raw[2])):
                disease_ids[key] = "DOID:" + term
        elif key in human:
            if table == "Event":
                evidence[key] = decode(raw[2])
            elif table in ("Pathway", "ReactionlikeEvent"):
                kinds[key] = table
                normal[key] = decode(raw[3])
            else:
                links[table][key].append((int(raw[1]), decode(raw[2])))

    wanted = set(human) | form_ids
    wanted.update(normal.values())
    wanted.update(evidence.values())
    for name, relation in links.items():
        if name != "Event_2_literatureReference":
            wanted.update(v for entries in relation.values() for _, v in entries)
    wanted = {v.encode() for v in wanted if v}
    classes, labels, stable, version = {}, {}, {}, {}
    lookup = {}
    # DatabaseObject precedes StableIdentifier in this release. Keep labels
    # only for event identifiers and linked metadata, never free-text summaries.
    for table, raw in rows(archive, {"DatabaseObject": 8, "StableIdentifier": 6}):
        if table == "DatabaseObject" and raw[0] in wanted:
            key, classes_key, label = map(decode, raw[:3])
            classes[key] = classes_key
            labels[key] = " ".join(label.split())
            if raw[6] != b"NULL":
                lookup[raw[6]] = key
        elif table == "StableIdentifier" and raw[0] in lookup:
            key = lookup[raw[0]]
            stable[key], version[key] = map(decode, raw[1:3])
    return kinds, classes, labels, stable, version, normal, evidence, disease_ids, pmids, links


def closure(start, next_ids):
    found = set(start)
    todo = list(found)
    while todo:
        for dest in next_ids.get(todo.pop(), ()):
            if dest not in found:
                found.add(dest)
                todo.append(dest)
    return found


# Use exact molecular forms for the event roles. Keep assembly constituents,
# alternatives, candidates and polymer units separate in the composition table.
COMPOSITION = {
    "Complex_2_hasComponent": "component", "EntitySet_2_hasMember": "member",
    "CandidateSet_2_hasCandidate": "candidate", "Polymer_2_repeatedUnit": "repeat",
}
ROLES = {
    "ReactionlikeEvent_2_input": "input", "ReactionlikeEvent_2_output": "output",
    "ReactionlikeEvent_2_catalystActivity": "catalyst",
    "ReactionlikeEvent_2_regulatedBy": "regulator",
}


def participants(archive, human):
    widths = {
        **dict.fromkeys(COMPOSITION, 4), **dict.fromkeys(ROLES, 4),
        "CatalystActivity": 5, "CatalystActivity_2_activeUnit": 4,
        "Regulation": 7, "GenomeEncodedEntity": 3, "Drug": 3,
        "EntityWithAccessionedSequence": 5, "SimpleEntity": 5,
        "ReferenceEntity": 4, "ReferenceIsoform": 2,
    }
    components = collections.defaultdict(list)
    units = collections.defaultdict(list)
    catalysts, regulators, accessions, refs, variants = {}, {}, {}, {}, {}
    external = set()
    pending = []
    for table, row in rows(archive, widths):
        key = row[0]
        if table in ROLES:
            if key.decode() in human:
                pending.append((key.decode(), ROLES[table], int(row[1]), row[2], decode(row[3])))
        elif table in COMPOSITION:
            components[key].append((COMPOSITION[table], int(row[1]), row[2]))
        elif table == "CatalystActivity":
            catalysts[key] = row[3]
        elif table == "CatalystActivity_2_activeUnit":
            units[key].append(row[2])
        elif table == "Regulation":
            regulators[key] = row[1]
        elif table == "Drug" or (table == "GenomeEncodedEntity" and row[1] not in (b"NULL", HUMAN.encode())):
            external.add(key)
        elif table in ("EntityWithAccessionedSequence", "SimpleEntity"):
            refs[key] = row[2 if table == "EntityWithAccessionedSequence" else 3]
        elif table == "ReferenceEntity" and row[2] in (b"2", b"114984"):
            # ReferenceDatabase 2 = UniProt, 114984 = ChEBI in release 99.
            namespace = "UniProt" if row[2] == b"2" else "ChEBI"
            accessions[key] = (namespace, decode(row[1]))
        elif table == "ReferenceIsoform":
            variants[key] = decode(row[1])

    roles = collections.defaultdict(list)
    for k, role, rank, obj, cls in pending:
        if role == "catalyst":
            form, active = catalysts[obj], units[obj]
        elif role == "regulator":
            form, active = regulators[obj], []
            role = cls
        else:
            form, active = obj, []
        if form != b"NULL":
            roles[k].append((role, rank, form.decode(), tuple(i.decode() for i in active)))
    form_ids = {v for entries in roles.values() for _, _, form, act in entries for v in (form, *act)}
    todo = list(form_ids)
    parts = {}
    while todo:
        k = todo.pop()
        parts[k] = [(role, rank, v.decode()) for role, rank, v in components.get(k.encode(), ())]
        for _, _, v in parts[k]:
            if v not in form_ids:
                form_ids.add(v)
                todo.append(v)
    xref = {}
    for form in form_ids:
        ref = refs.get(form.encode())
        if ref in accessions:
            namespace, accession = accessions[ref]
            xref[form] = (namespace, variants.get(ref) or accession)
    return roles, parts, xref, {v.decode() for v in external}


def export(name, columns, records):
    with (OUTPUT / name).open("wb") as dest:
        with gzip.GzipFile(filename="", mode="wb", fileobj=dest, mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as f:
                writer = csv.writer(f, delimiter="\t", lineterminator="\n")
                writer.writerow(columns.split())
                writer.writerows(records)


def join(entries):
    return "|".join(sorted(set(entries)))


def build(archive):
    human = species_filter(archive)
    roles, parts, xref, external = participants(archive, human)
    kinds, classes, labels, stable, versions, normal, evidence, disease_ids, pmids, links = read_data(
        archive, human, set(parts))
    events = {k for k in human if stable[k].startswith("R-HSA-")}
    by_id = {stable[k]: k for k in events}
    if len(by_id) != len(events):
        raise ValueError("Ambiguous stable event identifiers")
    paths = links["Pathway_2_hasEvent"]
    children = {k: {v for _, v in entries} for k, entries in paths.items()}
    parents = collections.defaultdict(set)
    for parent, members in children.items():
        for child in members:
            parents[child].add(parent)
    roots = set(paths) - parents.keys()
    descendants = {k: closure([k], children) for k in roots}
    if set.union(*descendants.values()) != events:
        raise ValueError("Human hierarchy and species records differ")
    root_ids = collections.defaultdict(set)
    for root, members in descendants.items():
        for key in members:
            root_ids[key].add(stable[root])

    # Keep all event keys. Limit names and molecule links to host work.
    restricted = {by_id["R-HSA-5663205"], by_id["R-HSA-9748784"]}
    terms = re.compile(
        r"viral|virus|bacteri|infecti|pathogen|vaccine|antibiotic|pharmacolog|therapeutic|"
        r"\bmicrob|fungal|parasite|\bdrug|\b[a-z]{4,}(?:mab|nib|parib|vir|ciclib|zomib)\b|"
        r"\b(?:HIV|HPV|EBV|HCV|HBV|SARS|COVID|HSV|HCMV|CMV|MERS|Influenza)\b", re.I)
    restricted.update(k for k in paths if "drug" in labels[k].lower())
    open_children = {k: v - restricted for k, v in children.items() if k not in restricted}
    only_context = events - closure(roots - restricted, open_children)
    only_context.update(k for k in events if terms.search(labels[k]))
    only_context.update(links["Event_2_relatedSpecies"])
    disease_branch = descendants[by_id["R-HSA-1643685"]]

    uses = collections.defaultdict(set)
    contains = collections.defaultdict(set)
    for event, entries in roles.items():
        for _, _, form, units in entries:
            uses[event].update((form, *units))
    for form, entries in parts.items():
        contains[form].update(v for _, _, v in entries)
    owners = collections.defaultdict(set)
    for relationships in (uses, contains):
        for k, values in relationships.items():
            for v in values:
                owners[v].add(k)
    external.update(k for k in parts if terms.search(labels[k]))
    only_context.update(events & closure(external, owners))
    # The molecular bridge is for native human events. Disease-only rows
    # retain their separate event identity and normal counterpart.
    native = closure(roots - restricted - {by_id["R-HSA-1643685"]}, open_children)
    normal_events = {k for k in native - only_context - paths.keys()
                     if not normal[k] and k not in links["Event_2_disease"]}
    bridged = normal_events & uses.keys()
    forms = closure({v for k in bridged for v in uses[k]}, contains)

    def values(relation, k):
        return [v for _, v in links[relation].get(k, ())]

    def key_order(keys):
        return sorted(keys, key=stable.__getitem__)

    def details():
        for k in key_order(events):
            inferred = values("Event_2_inferredFrom", k)
            diseases = values("Event_2_disease", k)
            inside = k not in only_context
            fields = (
                stable[k], versions[k], classes[k], "host" if inside else "index_only",
                labels[k] if inside else "", join(root_ids[k]), join(stable[p] for p in parents[k]),
                len(children.get(k, ())), int(k in disease_branch), len(diseases),
                stable.get(normal[k], ""), len(inferred), labels.get(evidence[k], ""),
            )
            compartments = values(kinds[k] + "_2_compartment", k)
            extra = (
                join(disease_ids[v] for v in diseases if v in disease_ids),
                join(labels[c] for c in compartments),
                join(stable[v] for v in inferred),
                join(pmids[v] for v in values("Event_2_literatureReference", k) if v in pmids),
            ) if inside else ("", "", "", "")
            if k in paths:
                coverage = "container"
            elif not inside:
                coverage = "index_only"
            elif k not in normal_events:
                coverage = "disease_context"
            else:
                coverage = "linked" if k in bridged else "unresolved"
            yield fields + extra + (coverage,)

    def edges():
        for parent in key_order(paths):
            for rank, child in sorted(paths[parent]):
                yield stable[parent], rank, stable[child], classes[child]

    def branches():
        for k in sorted(roots, key=labels.__getitem__):
            members = descendants[k]
            n_paths = len(members & paths.keys())
            active = members - only_context
            yield (stable[k], labels[k], n_paths, len(members) - n_paths,
                   len(active - paths.keys()), len(members & bridged), join(stable[v] for v in children[k]))

    def references():
        multi = human - events
        supported = collections.defaultdict(set)
        for k in events:
            for v in values("Event_2_inferredFrom", k):
                if v in multi:
                    supported[v].add(stable[k])
        for k in key_order(multi):
            yield stable[k], versions[k], classes[k], join(supported[k])

    def form_id(k):
        return stable[k]

    def role_records():
        for k in key_order(bridged):
            for role, rank, v, units in sorted(roles[k]):
                yield stable[k], role, rank, form_id(v), join(form_id(u) for u in units)

    def form_records():
        for v in sorted(forms, key=form_id):
            yield (form_id(v), versions.get(v, ""), classes[v], labels[v],
                   *xref.get(v, ("", "")), len(parts[v]))

    def constituents():
        for v in sorted(forms, key=form_id):
            for role, rank, item in sorted(parts[v]):
                yield form_id(v), role, rank, form_id(item)

    OUTPUT.mkdir(parents=True, exist_ok=True)
    export("reactome.tsv.gz", "event_id version kind scope name root_ids parent_ids n_children "
           "disease_branch n_disease_terms normal_id n_inferred_from evidence_type disease_ids compartments "
           "inferred_from pmids bridge", details())
    export("reactome-membership.tsv.gz", "pathway_id source_rank child_id child_kind", edges())
    export("reactome-branches.tsv.gz", "root_id name pathways reaction_like host_reaction_like linked child_ids",
           branches())
    export("reactome-multispecies.tsv.gz", "source_id version kind human_event_ids", references())
    export("reactome-roles.tsv.gz", "event_id role source_rank form_id active_unit_ids", role_records())
    export("reactome-forms.tsv.gz", "form_id version kind name namespace accession n_parts", form_records())
    export("reactome-parts.tsv.gz", "form_id relation source_rank part_id", constituents())
    print(f"{len(roots)} roots, {len(paths)} pathways, {len(events - paths.keys())} reaction-like events")
    print(f"{len(events - only_context)} host labels, {len(only_context)} index-only IDs")
    print(f"{len(bridged)} of {len(normal_events)} eligible reactions linked to {len(forms)} forms")


def table(suffix=""):
    path = OUTPUT / f"reactome{suffix}.tsv.gz"
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def browse(parent):
    if not parent:
        for row in table("-branches"):
            print(row["root_id"], row["name"], row["reaction_like"], sep="\t")
        return
    records = {r["event_id"]: r for r in table()}
    forms = {r["form_id"]: r for r in table("-forms")}
    if parent in records:
        row = records[parent]
        print(parent, row["kind"], row["name"] or "[index only]", sep="\t")
        for field in ("parent_ids", "normal_id", "inferred_from", "disease_ids", "compartments", "pmids", "bridge"):
            if value := row[field]:
                print(field, value, sep="\t")
        for edge in table("-membership"):
            if edge["pathway_id"] == parent:
                key = edge["child_id"]
                child = records[key]
                print(key, child["kind"], child["n_children"], child["name"] or "[index only]", sep="\t")
        for edge in table("-roles"):
            if edge["event_id"] == parent:
                key = edge["form_id"]
                print(key, edge["role"], forms[key]["name"], edge["active_unit_ids"], sep="\t")
    elif parent in forms:
        row = forms[parent]
        print(parent, row["kind"], row["name"], row["namespace"], row["accession"], sep="\t")
        for edge in table("-parts"):
            if edge["form_id"] == parent:
                k = edge["part_id"]
                part = forms[k]
                print(k, edge["relation"], part["name"], part["namespace"], part["accession"], sep="\t")
    else:
        raise SystemExit("Use an unversioned event or form identifier from this inventory")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--rebuild", type=Path, metavar="ARCHIVE", help=SOURCE)
    action.add_argument("--children", metavar="ID", help="show one event or physical form with its direct links")
    args = parser.parse_args()
    if args.rebuild:
        build(args.rebuild)
    else:
        browse(args.children)
