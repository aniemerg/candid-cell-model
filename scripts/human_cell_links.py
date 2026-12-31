"""Cross-link cell types across atlas, CAGE and distal-enhancer tables (exact IDs only)."""

import csv
import re
from collections import defaultdict
from pathlib import Path

CL_ID = re.compile(r"CL:\d{7}")
OUT_FIELDS = ("cl_id", "label", "atlas_scope", "atlas_tables", "state_words",
              "development_anatomy", "n_cage_samples", "n_cage_libraries",
              "cage_libraries", "enhancer_annotations", "enhancer_files")


def _rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _join(values):
    return "|".join(sorted(set(values)))


def build(root):
    root = Path(root)
    meta = {}
    for name in ("contexts.tsv", "contexts-unconfirmed.tsv"):
        for row in _rows(root / name):
            cl_id = (row.get("cl_id") or "").strip()
            if not cl_id:
                continue
            if cl_id in meta:
                raise ValueError(f"duplicate metadata row for {cl_id}")
            meta[cl_id] = row
    anatomy = defaultdict(set)
    for row in _rows(root / "development-cells.tsv"):
        cl_id = (row.get("cl_id") or "").strip()
        anatomy_id = (row.get("anatomy_id") or "").strip()
        if cl_id and anatomy_id:
            anatomy[cl_id].add(anatomy_id)
    samples = defaultdict(set)
    libraries = defaultdict(set)
    for row in _rows(root / "cage-samples.tsv"):
        if (row.get("selected") or "").strip() != "1":
            continue
        ids = {k for k in row["ontology_ids"].split("|") if CL_ID.fullmatch(k)}
        for cl_id in ids:
            samples[cl_id].add(row["sample_id"])
            libraries[cl_id].add(row["library_id"])
    annotations = defaultdict(set)
    files = defaultdict(set)
    for row in _rows(root / "distal-index.tsv"):
        cl_id = (row.get("cl_id") or "").strip()
        if not cl_id:
            continue
        annotations[cl_id].add((row.get("annotation") or "").strip())
        files[cl_id].add((row.get("file") or "").strip())
    ids = set(meta) | set(anatomy) | set(samples) | set(annotations) | set(files)
    lines = ["\t".join(OUT_FIELDS)]
    for cl_id in sorted(ids):
        row = meta.get(cl_id, {})
        lines.append("\t".join((cl_id, (row.get("label") or "").strip(),
            (row.get("atlas_scope") or "").strip(), (row.get("atlas_tables") or "").strip(),
            (row.get("state_words") or "").strip(), _join(anatomy[cl_id]),
            str(len(samples[cl_id])), str(len(libraries[cl_id])),
            _join(libraries[cl_id]), _join(annotations[cl_id]), _join(files[cl_id]))))
    out = root / "cell-links.tsv"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    build(Path(__file__).resolve().parents[1] / "docs" / "human-work")
