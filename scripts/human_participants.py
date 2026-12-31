"""Human protein/chemical -> Reactome event participation index.

Reads only the supplied public Reactome 99 TSV exports (reactome-forms.tsv.gz,
reactome-parts.tsv.gz, reactome-roles.tsv.gz) and writes
reactome-participants.tsv.gz.  No network access and no model imports.

Reactome release 99. See docs/human-work/reactome.md for licensing.
A form can be reachable by several paths. Keep alternatives separate from
required components. Duplicate source ranks do not imply extra mechanisms.
"""

from __future__ import annotations

import csv
import gzip
import io
from pathlib import Path

COLUMNS = (
    "namespace",
    "accession",
    "event_id",
    "role",
    "form_id",
    "leaf_id",
    "path_type",
)
COMPONENT = "component"
POSSIBLE = "possible"
DIRECT = "direct"
COMPONENT_RELATION = "component"
PARTICIPANT_NAMESPACES = ("UniProt", "ChEBI")

_REQUIRED = {
    "reactome-forms.tsv.gz": (
        "form_id",
        "version",
        "kind",
        "name",
        "namespace",
        "accession",
        "n_parts",
    ),
    "reactome-parts.tsv.gz": ("form_id", "relation", "source_rank", "part_id"),
    "reactome-roles.tsv.gz": (
        "event_id",
        "role",
        "source_rank",
        "form_id",
        "active_unit_ids",
    ),
}


def _read_tsv(root: Path, name: str) -> list[dict[str, str]]:
    """Read one gzipped TSV export, checking that required columns are present."""
    with gzip.open(root / name, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        missing = [c for c in _REQUIRED[name] if c not in fields]
        if missing:
            raise ValueError(f"{name}: missing columns {missing}")
        return list(reader)


def _part_edges(
    parts: list[dict[str, str]],
) -> dict[str, tuple[tuple[str, str], ...]]:
    """parent form_id -> unique (part_id, edge path_type) pairs; source_rank ignored."""
    seen: dict[str, set[tuple[str, str]]] = {}
    for row in parts:
        parent = row["form_id"].strip()
        part = row["part_id"].strip()
        if not parent or not part:
            continue
        kind = (
            COMPONENT
            if row["relation"].strip() == COMPONENT_RELATION
            else POSSIBLE
        )
        seen.setdefault(parent, set()).add((part, kind))
    return {k: tuple(sorted(v)) for k, v in seen.items()}


def _form_accessions(
    forms: list[dict[str, str]],
) -> dict[str, tuple[tuple[str, str], ...]]:
    """form_id -> unique (namespace, accession) pairs; only UniProt and ChEBI."""
    out: dict[str, set[tuple[str, str]]] = {}
    for row in forms:
        form = row["form_id"].strip()
        namespace = row["namespace"].strip()
        accession = row["accession"].strip()
        if not form or not accession or namespace not in PARTICIPANT_NAMESPACES:
            continue
        out.setdefault(form, set()).add((namespace, accession))
    return {k: tuple(sorted(v)) for k, v in out.items()}


def _event_rows(roles, edges):
    """Cache only completed traversals. Active units can themselves be complexes."""
    from functools import lru_cache

    @lru_cache(None)
    def reachable(root):
        stack = [(root, DIRECT)]
        visited = set()
        while stack:
            node, path = stack.pop()
            if (node, path) in visited:
                continue
            visited.add((node, path))
            for part, kind in edges.get(node, ()):
                if part != root:
                    stack.append((part, POSSIBLE if POSSIBLE in (kind, path) else COMPONENT))
        return visited

    for row in roles:
        roots = [(row["form_id"], row["role"])]
        roots.extend((unit, "active_unit") for unit in row["active_unit_ids"].split("|") if unit)
        for form, role in roots:
            for leaf, path_type in reachable(form):
                yield row["event_id"], role, form, leaf, path_type


def build(root: Path) -> Path:
    """Build the participant index under `root` and return the written path."""
    forms = _read_tsv(root, "reactome-forms.tsv.gz")
    parts = _read_tsv(root, "reactome-parts.tsv.gz")
    roles = _read_tsv(root, "reactome-roles.tsv.gz")
    edges = _part_edges(parts)
    accessions = _form_accessions(forms)

    out_rows: set[tuple[str, str, str, str, str, str, str]] = set()
    for event_id, role, form_id, leaf_id, path_type in _event_rows(roles, edges):
        for namespace, accession in accessions.get(leaf_id, ()):
            out_rows.add(
                (
                    namespace,
                    accession,
                    event_id,
                    role,
                    form_id,
                    leaf_id,
                    path_type,
                )
            )

    target = root / "reactome-participants.tsv.gz"
    with gzip.GzipFile(target, "wb", mtime=0) as raw:
        with io.TextIOWrapper(raw, encoding="utf-8", newline="") as text:
            text.write("\t".join(COLUMNS) + "\n")
            for row in sorted(out_rows):
                text.write("\t".join(row) + "\n")
    return target


if __name__ == "__main__":
    build(Path(__file__).resolve().parents[1] / "docs" / "human-work")
