"""Index Cell Ontology human-view contexts and Human Reference Atlas ASCT+B links."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import defaultdict
from pathlib import Path
import re
import unicodedata

OUTPUT = Path(__file__).resolve().parents[1] / "docs/human-work"
# The three release assets and their acquisition commands are in contexts.md.
SHA256 = {
    "cl.obo": "0c3600dd361a99fd35b9a139a282a5ce2d4c877e4f1aeda8b5c577e4aa5600b0",
    "human-view.obo": "a34f447ca6bdc8394657da58dc8be04d0e1a7ca7c9544707c4d46fdb21118446",
    "hra-asctb-all.v2.6.json": "c4ba363397d32700b4ae5a344325b8279a6740082163f3c77e1093e053a32902",
}
ROOT = "CL:0000000"
EXCLUDED_BRANCHES = {"CL:0001034", "CL:0001061"}  # cell in vitro, abnormal cell
STATE_WORDS = re.compile(
    r"\b(?:quiescent|activated|resting|naive|naïve|memory|effector|mature|immature|"
    r"(?:non-)?terminally differentiated|migratory|proliferating|cycling|dividing|"
    r"senescent|dormant|exhausted|apoptotic|postmitotic)\b", re.IGNORECASE
)


def read(folder, name):
    raw = (folder / name).read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256[name]:
        raise ValueError(f"Expected pinned {name} from docs/human-work/contexts.md")
    return raw.decode("utf-8")


def write(name, columns, rows):
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(columns.split())
    writer.writerows(rows)
    data = buf.getvalue().encode("utf-8")
    with (OUTPUT / name).open("wb") as dest:
        if name.endswith(".gz"):
            with gzip.GzipFile(filename="", mode="wb", fileobj=dest, mtime=0) as zipped:
                zipped.write(data)
        else:
            dest.write(data)


def terms(obo):
    # Only [Term] stanzas that use CL IDs. Imported ontologies and typedefs are out.
    for stanza in obo.split("\n\n"):
        if stanza.startswith("[Term]\nid: CL:"):
            lines = stanza.splitlines()
            yield lines[1].split()[1], lines[2:]


def targets(lines, prefix):
    return {line[len(prefix):].split()[0] for line in lines if line.startswith(prefix + "CL:")}


def eligible(parents):
    excluded = set(EXCLUDED_BRANCHES)
    while True:
        children = {key for key, refs in parents.items() if refs & excluded}
        if children <= excluded:
            return parents.keys() - excluded - {ROOT}
        excluded.update(children)


def normalise(label):
    return " ".join(unicodedata.normalize("NFC", label).casefold().split())


def label_index(view):
    names, synonyms = {}, {}
    for key, lines in view.items():
        names[key] = next(line[6:] for line in lines if line.startswith("name: "))
        synonyms[key] = {
            normalise(match[1]) for line in lines
            if (match := re.match(r'^synonym: "(.*)" EXACT ', line))
        }
    return names, synonyms


def match_cell(cell, full, allowed, names, synonyms):
    key = cell["id"]
    label = normalise(cell["rdfs_label"])
    if not key:
        return "missing_id"
    if not key.startswith("CL:"):
        return "other_vocabulary" if ":" in key else "invalid_id"
    if key not in full:
        return "unknown_cl"
    if "is_obsolete: true" in full[key]:
        return "obsolete"
    if key not in names:
        return "outside_view"
    if key not in allowed:
        return "excluded"
    if not label:
        return "missing_label"
    if label == normalise(names[key]):
        return "primary"
    if label in synonyms[key]:
        return "exact_synonym"
    return "label_conflict"


def atlas_links(tables, full, allowed, names, synonyms):
    sources, links = [], []
    hits = defaultdict(list)
    for slug, table in sorted(tables.items()):
        metadata = table["metadata"]
        for row in table["data"]:
            structures = row["anatomical_structures"]
            structure = structures[-1] if structures else {}
            cells = row["cell_types"]
            for level, cell in enumerate(cells, 1):
                key = f"HRA2.6.{slug}.{row['rowNumber']}.CT{level}"
                position = "terminal" if level == len(cells) else "ancestor"
                status = match_cell(cell, full, allowed, names, synonyms)
                linked = cell["id"] if status in ("primary", "exact_synonym") else ""
                if linked:
                    hits[linked].append((slug, position))
                links.append((
                    key, linked, status, slug, row["rowNumber"], level, position,
                    cell["id"], cell["rdfs_label"], cell["name"],
                    structure.get("id", ""), structure.get("name", ""),
                ))
        sources.append((
            slug, metadata["version"], metadata["date"], metadata["data_doi"],
            metadata["title"], " | ".join(metadata["author_names"]),
        ))
    write("contexts-sources.tsv", "table version date doi title authors", sources)
    write("contexts-atlas.tsv.gz",
          "atlas_id cl_id match table row ct_level position raw_id rdfs_label name as_id as_name",
          links)
    return hits


def inventory(folder):
    full = dict(terms(read(folder, "cl.obo")))
    view = dict(terms(read(folder, "human-view.obo")))
    parents = {key: targets(lines, "is_a: ") for key, lines in view.items()}
    allowed = eligible(parents)
    names, synonyms = label_index(view)
    tables = json.loads(read(folder, "hra-asctb-all.v2.6.json"))
    OUTPUT.mkdir(parents=True, exist_ok=True)
    hits = atlas_links(tables, full, allowed, names, synonyms)
    linked, unconfirmed, states = [], [], []
    for key in sorted(allowed):
        links = hits.get(key, [])
        terminal = sum(position == "terminal" for _, position in links)
        scope = "terminal" if terminal else "ancestor_only" if links else "unconfirmed"
        taxon = any(line.split()[:3] == ["relationship:", "RO:0002162", "NCBITaxon:9606"]
                    for line in full[key])
        words = STATE_WORDS.findall(names[key].casefold())
        record = (
            key, names[key], scope, int(taxon), "|".join(sorted(set(words))),
            "|".join(sorted(parents[key])),
            "|".join(sorted(targets(view[key], "relationship: RO:0002202 "))),
            "|".join(sorted(targets(view[key], "relationship: RO:0002207 "))),
            terminal, len(links) - terminal, "|".join(sorted({slug for slug, _ in links})),
        )
        (linked if links else unconfirmed).append(record)
        if words:
            states.append(record)
    columns = ("cl_id label atlas_scope direct_taxon_9606 state_words is_a develops_from "
               "directly_develops_from n_terminal n_ancestor atlas_tables")
    write("contexts.tsv", columns, linked)
    write("contexts-unconfirmed.tsv", columns, unconfirmed)
    write("contexts-states.tsv", columns, states)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    inventory(parser.parse_args().source_dir)
