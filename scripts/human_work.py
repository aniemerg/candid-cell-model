#!/usr/bin/env python3
"""List/query independently curated human inventory tables in docs/human-work.

Tables are TSV (*.tsv, *.tsv.gz). Evidence IDs mark observations only; any
transfer or mechanism claim is an assumption, and activation is not inferred.
"""
import csv
import gzip
import sys
from contextlib import contextmanager
from pathlib import Path

TABLES_DIR = Path(__file__).resolve().parents[1] / "docs" / "human-work"
USAGE = "usage: human_work.py | human_work.py TABLE [FIELD=VALUE ...] [--contains] [--limit N] [--select F1,F2]"


def table_files():
    found = {}
    for path in sorted(TABLES_DIR.glob("*.tsv")) + sorted(TABLES_DIR.glob("*.tsv.gz")):
        stem = path.name[:-7] if path.name.endswith(".tsv.gz") else path.name[:-4]
        found.setdefault(stem, path)
    return sorted(found.items())


@contextmanager
def read_rows(path):
    if path.name.endswith(".gz"):
        handle = gzip.open(path, "rt", encoding="utf-8", newline="")
    else:
        handle = open(path, "r", encoding="utf-8", newline="")
    try:
        reader = csv.DictReader(handle, delimiter="\t")
        yield list(reader.fieldnames or []), reader
    finally:
        handle.close()


def parse_args(argv):
    table, filters, contains, limit, select = argv[0], [], False, 25, None
    i = 1
    while i < len(argv):
        arg = argv[i]
        if arg == "--contains":
            contains = True
        elif arg in ("--limit", "--select"):
            i += 1
            if i >= len(argv):
                sys.exit(f"error: {arg} requires a value")
            if arg == "--limit":
                try:
                    limit = int(argv[i])
                except ValueError:
                    sys.exit("error: --limit must be an integer")
                if limit < 0:
                    sys.exit("error: --limit must be >= 0")
            else:
                select = [f.strip() for f in argv[i].split(",") if f.strip()]
        elif "=" in arg:
            filters.append(arg.split("=", 1))
        else:
            sys.exit(f"error: unsupported argument: {arg}")
        i += 1
    return table, filters, contains, limit, select


def main(argv):
    if argv and argv[0] in ("-h", "--help"):
        print(USAGE)
        return 0
    tables = table_files()
    if not argv:
        for stem, path in tables:
            with read_rows(path) as (header, _):
                print(f"{stem}\t" + ",".join(header))
        return 0
    table, filters, contains, limit, select = parse_args(argv)
    lookup = dict(tables)
    if table not in lookup:
        sys.exit(f"error: unknown table: {table}")
    with read_rows(lookup[table]) as (header, rows):
        return write_matches(header, rows, filters, contains, limit, select)


def write_matches(header, rows, filters, contains, limit, select):
    fields = set(header)
    for field in [f for f, _ in filters] + (select or []):
        if field not in fields:
            sys.exit(f"error: unknown field: {field}")
    out_fields = select if select is not None else header
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(out_fields)
    shown = 0
    for row in rows:
        if not all(matches(row.get(f, ""), v, contains) for f, v in filters):
            continue
        writer.writerow([row.get(f, "") for f in out_fields])
        shown += 1
        if limit and shown >= limit:
            break
    return 0


def matches(cell, value, contains):
    return value.lower() in cell.lower() if contains else cell == value


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
