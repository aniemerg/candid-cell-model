"""Map literal Reactome event IDs to public source locations without loading code."""

import argparse
from collections import defaultdict
import csv
import gzip
import io
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = "350f0b5c8a7219ca4ab31ee8848848b6e2409981"
OUTPUT = ROOT / "docs/human-work/event-files.tsv"
EVENT = re.compile(r"(?<![\w-])(R-HSA-[0-9]+)(?:\.([0-9]+))?(?![\w-]|\.\d)")
EXCLUDE = re.compile(
    r"(^|[/_.-])(samples?|examples?|tests?|fixtures?|demos?|tutorials?|benchmarks?)([/_.-]|$)",
    re.I,
)


def rows(repo, name):
    data = subprocess.check_output(
        ["git", "show", f"{SNAPSHOT}:docs/human-work/{name}"], cwd=repo
    )
    if name.endswith(".gz"):
        data = gzip.decompress(data)
    return csv.DictReader(io.StringIO(data.decode()), delimiter="\t")


def topic_events(repo):
    # Same selection as human_topics.py, from the underlying public release tables.
    roots = {r["root_id"] for r in rows(repo, "branches.tsv")}
    return {
        row["event_id"]: row["version"] for row in rows(repo, "reactome.tsv.gz")
        if row["scope"] == "host" and row["bridge"] == "linked"
        and roots.intersection(row["root_ids"].split("|"))
    }


def leads(repo, events):
    # Ignore working files, generated indexes, calibration, documentation and tests.
    # No text from a matched source line is copied into the output.
    lines = subprocess.check_output(
        ["git", "grep", "--no-color", "--no-heading", "--no-break", "--full-name", "-nF",
         "R-HSA-", SNAPSHOT, "--", "runs/*.py", "runs/*.tsv", "runs/*.csv"],
        cwd=repo,
    )
    found = defaultdict(set)
    for row in lines.decode().splitlines():
        _, path, line, text = row.split(":", 3)
        if EXCLUDE.search(path) or path.startswith("runs/contributions/_"):
            continue
        for key, version in EVENT.findall(text):
            if key in events:
                found[key].add((path, int(line), version))
    return found


def build(repo):
    events = topic_events(repo)
    found = leads(repo, events)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("event_id", "version", "status", "cited_version", "path", "line", "github_path"))
        for key, version in sorted(events.items()):
            if not found.get(key):
                writer.writerow((key, version, "no_lead", "", "", "", ""))
                continue
            for path, line, cited in sorted(found[key]):
                relation = "unversioned" if not cited else ("same_version" if cited == version else "other_version")
                writer.writerow((key, version, relation, cited, path, line,
                                 f"blob/{SNAPSHOT}/{path}#L{line}"))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repository", type=Path, default=ROOT,
                     help="Git checkout containing the pinned public commit")
    build(cli.parse_args().repository.resolve())
