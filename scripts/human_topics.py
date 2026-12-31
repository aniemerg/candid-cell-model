"""Generate a compact Markdown index of human pathway work lists.

Each linked host Reactome event belongs to every root branch it names. The
files are navigation aids only. Reactome event identifiers and versions
remain the stable keys.
"""
from __future__ import annotations

import csv
import gzip
from pathlib import Path

OUTPUT_FIELDS = [
    "event_id", "version", "event", "kind", "parent", "compartments",
    "inferred_count", "first_pmid",
]
ATTRIBUTION = "Derived from [Reactome release 99](https://reactome.org/download-data), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Rebuild with `python3 scripts/human_topics.py` after updating the event tables."


def _rows(path: Path, delimiter: str) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return [
            {key: (value or "").strip() for key, value in row.items()}
            for row in csv.DictReader(handle, delimiter=delimiter)
        ]


def _values(text: str) -> list[str]:
    return list(dict.fromkeys(part.strip() for part in text.split("|") if part.strip()))


def _int(text: str) -> int:
    return int(text) if text.isdigit() else 0


def _cell(text: str) -> str:
    return " ".join(text.replace("|", "/").split())


def _md_cell(text: str) -> str:
    return _cell(text).replace("\\", "\\\\")


def build(root: Path) -> None:
    branches = _rows(root / "branches.tsv", "\t")
    with gzip.open(root / "reactome.tsv.gz", "rt", encoding="utf-8", newline="") as handle:
        events = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in csv.DictReader(handle, delimiter="\t")
        ]
    linked = [
        event for event in events
        if event.get("bridge") == "linked" and event.get("scope") == "host"
    ]
    parent_names: dict[tuple[str, str], str] = {}
    for event in events:
        name = _cell(event.get("name", ""))
        if event.get("scope") == "host" and event.get("bridge") == "container" and name:
            for branch in _values(event["root_ids"]):
                parent_names[(event["event_id"], branch)] = name
    grouped: dict[str, list[dict[str, str]]] = {}
    for event in linked:
        for root_id in _values(event.get("root_ids", "")):
            grouped.setdefault(root_id, []).append(event)

    out = root / "topics"
    out.mkdir(parents=True, exist_ok=True)
    index = [
        "# Human pathway work lists",
        "",
        "Choose a branch, then open its TSV on GitHub and search for a molecular action. The parent column shows one of its immediate pathways within that branch. "
        "An event in several branches appears once in each branch. Moving "
        "between branches does not create a different reaction. Names may be "
        "shared, so event ID and version keep the key. The first PMID is "
        "navigation only and is not an evidence claim. Reactome lists some "
        "features as inferred from another event. Those transfers are not "
        "direct observations of this event.",
        "",
        "The linked events column counts the rows in the branch work list. The "
        "reaction-like events column counts all reaction-like events in the "
        "branch, including events not linked here. The work lists sit beside "
        "[the event hierarchy](reactome.md) and [the molecule index](participants.md), "
        "which cover the event table and participant detail.",
        "",
        "| Branch | Name | Linked events | Reaction-like events | Work list |",
        "| --- | --- | ---: | ---: | --- |",
    ]
    seen: set[str] = set()
    for branch in branches:
        root_id = branch["root_id"]
        if not root_id or root_id in seen:
            continue
        seen.add(root_id)
        entries = {}
        for event in grouped.get(root_id, []):
            entries.setdefault((event["event_id"], event["version"]), event)
        rows = []
        for event in entries.values():
            parents = sorted(
                name for parent_id in _values(event.get("parent_ids", ""))
                if (name := parent_names.get((parent_id, root_id)))
            )
            pmids = _values(event.get("pmids", ""))
            inferred_text = event.get("inferred_from", "")
            rows.append({
                "event_id": event["event_id"],
                "version": event["version"],
                "event": _cell(event.get("name", "")),
                "kind": _cell(event.get("kind", "")),
                "parent": parents[0] if parents else "",
                "compartments": _cell(event.get("compartments", "")),
                "inferred_count": str(len(_values(inferred_text))) if inferred_text
                else str(_int(event.get("n_inferred_from", ""))),
                "first_pmid": pmids[0] if pmids else "",
            })
        rows.sort(key=lambda row: (
            row["parent"], row["event"], row["event_id"], row["version"]
        ))
        with (out / f"{root_id}.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=OUTPUT_FIELDS, delimiter="\t",
                lineterminator="\n", extrasaction="ignore"
            )
            writer.writeheader()
            writer.writerows(rows)
        name = _md_cell(branch.get("name", "")) or root_id
        reaction_like = branch.get("reaction_like", "")
        index.append(
            f"| {root_id} | {name} | {len(rows)} | {reaction_like} | "
            f"[{root_id}.tsv](topics/{root_id}.tsv) |"
        )
    index.extend(["", ATTRIBUTION, ""])
    (root / "topics.md").write_text("\n".join(index), encoding="utf-8")


if __name__ == "__main__":
    build(Path(__file__).resolve().parents[1] / "docs" / "human-work")
