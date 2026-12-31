"""Index human stage, anatomy and cell references from three pinned OBO files."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from pathlib import Path
import re


OUT = Path(__file__).resolve().parents[1] / "docs/human-work"
# Source URLs, release dates and attribution are in development.md.
SHA256 = {
    "hsapdv.obo": "2fd1c669eb8c96a90ed67ae66603ac1322709832f4d0c23de8bb4a59e8741da9",
    "ehdaa2.obo": "544bde20316d27ebdc44397cdecec8b0958973e5999e21117ab13a6ab8866495",
    "human-view.obo": "a34f447ca6bdc8394657da58dc8be04d0e1a7ca7c9544707c4d46fdb21118446",
}
TIMES = "start_dpf end_dpf start_mpb end_mpb start_ypb end_ypb month_of_gestation"
ANATOMY = "starts_at ends_at part_of develops_from located_in develops_in attached_to is_a"


def read(folder, filename):
    content = (folder / filename).read_bytes()
    if hashlib.sha256(content).hexdigest() != SHA256[filename]:
        raise ValueError(f"Expected pinned {filename} from docs/human-work/development.md")
    result = {}
    # Some stanzas have more than one intervening blank line.
    for stanza in re.split(r"(?m)(?=^\[\w+\]$)", content.decode("utf-8")):
        if not stanza.startswith("[Term]\n"):
            continue
        lines = stanza.splitlines()[1:]
        if "is_obsolete: true" in lines:
            continue
        fields = defaultdict(list)
        for line in lines:
            tag, _, value = line.partition(": ")
            if tag == "name":
                fields[tag].append(value)
            elif tag in ("id", "is_a", "xref"):
                fields[tag].append(value.split()[0])
            elif tag in ("relationship", "property_value"):
                relation, target, *_ = value.split()
                fields[relation].append(target.strip('"'))
        result[fields["id"][0]] = fields
    return result


def label(term):
    return term["name"][0]


def join(values):
    return "|".join(sorted(set(values)))


def write(suffix, columns, rows):
    path = OUT / f"development-{suffix}.tsv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def stage_index(stages, anatomy):
    starts = Counter(t for a in anatomy.values() for t in a["starts_at"])
    ends = Counter(t for a in anatomy.values() for t in a["ends_at"])
    columns = "is_a part_of immediately_preceded_by preceded_by " + TIMES
    rows, markers = [], []
    for key, s in stages.items():
        # Keep release order and numeric annotations as written, without
        # converting months, years or embryonic reference days to a common clock.
        xrefs = join(t for t in s["xref"] if t.startswith("UBERON:"))
        rows.append((key, label(s), *(join(s[p]) for p in columns.split()),
                     xrefs, starts[key], ends[key], len(s["has_stage_marker"])))
        for target in s["has_stage_marker"]:
            name, start, status = "", "", "external_id"
            if target in anatomy:
                name = label(anatomy[target])
                start = join(anatomy[target]["starts_at"])
                status = "same_id" if start == key else "different_id" if start else "no_start"
            markers.append((key, label(s), target, name, start, status))
    write("stages", "stage_id label " + columns + " uberon_xref n_starts n_ends n_markers", rows)
    write("markers", "stage_id stage_label marker_id anatomy_label starts_at comparison", markers)


def anatomy_index(anatomy, all_terms):
    rows, references = [], Counter()
    for key, entity in anatomy.items():
        rows.append((key, label(entity), *(join(entity[p]) for p in ANATOMY.split())))
        references.update(t for p in ANATOMY.split() for t in entity[p]
                          if t.startswith(("AEO:", "CARO:")))
    write("anatomy", "anatomy_id label " + ANATOMY, rows)
    write("classes", "class_id label n_references",
          ((key, label(all_terms[key]), n) for key, n in sorted(references.items())))


def cell_index(anatomy, all_terms, view):
    contexts = {}
    for filename in ("contexts.tsv", "contexts-unconfirmed.tsv"):
        with (OUT / filename).open(encoding="utf-8", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                contexts[row["cl_id"]] = row
    rows = []
    # The direct xref points from the current cell term to an EHDAA2 ID.
    for cell, term in view.items():
        for target in term["xref"]:
            if target in anatomy and cell in contexts:
                rows.append((target, label(anatomy[target]), "cl_xref", "", "", cell, "",
                             label(term), "current_xref", cell, contexts[cell]["atlas_scope"]))

    # The separate anatomical class path describes the generic AEO class.
    # Keep old CL labels to expose concept drift across releases.
    for key, entity in anatomy.items():
        for via in entity["is_a"]:
            if not via.startswith(("AEO:", "CARO:")):
                continue
            for cell in all_terms[via]["has_part"]:
                if not cell.startswith("CL:"):
                    continue
                old = label(all_terms[cell])
                current = label(view[cell]) if cell in view else ""
                matched, scope = "", ""
                if cell not in contexts:
                    status = "outside_contexts"
                elif current != old:
                    status = "label_changed"
                else:
                    status, matched, scope = "same_label", cell, contexts[cell]["atlas_scope"]
                rows.append((key, label(entity), "class_has_part", via, label(all_terms[via]),
                             cell, old, current, status, matched, scope))
    write("cells", "anatomy_id anatomy_label path class_id class_label raw_cl_id "
          "historical_label human_view_label status cl_id atlas_scope", sorted(rows))


def main(folder):
    stages = read(folder, "hsapdv.obo")
    entities = read(folder, "ehdaa2.obo")
    anatomy = {k: v for k, v in entities.items() if k.startswith("EHDAA2:")}
    view = read(folder, "human-view.obo")
    stage_index(stages, anatomy)
    anatomy_index(anatomy, entities)
    cell_index(anatomy, entities, view)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    main(parser.parse_args().source_dir)
