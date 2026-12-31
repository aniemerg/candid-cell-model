"""Index experimental human miRNA target annotations in the pinned GOA tables.

Only use local public reference tables. See docs/human-work/mirna.md for scope.
"""

import csv
from collections import defaultdict
import gzip
import io
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1] / "docs/human-work"
# Each category follows the asserted term, without GO ancestor propagation.
BINDING = {
    "GO:1903231": "base_pair_repressor",
    "GO:0003730": "utr3_binding",
    "GO:1990715": "cds_binding",
}
SILENCING = {
    "GO:0035195": "silencing",
    "GO:0035278": "translation_inhibition",
    "GO:0035279": "mrna_destabilization",
}
EXPRESSION = {
    "GO:0010629": "expression_negative",
    "GO:0010628": "expression_positive",
}
CATEGORIES = {**BINDING, **SILENCING, **EXPRESSION}
EXPERIMENTAL = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP"}


def read(name):
    path = ROOT / name
    opener = gzip.open if name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write(name, header, rows):
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(header.split())
    writer.writerows(rows)
    data = buf.getvalue().encode("utf-8")
    with (ROOT / name).open("wb") as stream:
        if name.endswith(".gz"):
            with gzip.GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as zipped:
                zipped.write(data)
        else:
            stream.write(data)


def joined(items):
    return "|".join(sorted(set(items)))


def target_index(wanted, rna):
    """Keep only exact identifiers independently placed in human reference tables."""
    targets = {}
    for r in read("proteins.tsv.gz"):
        key = "UniProtKB:" + r["accession"]
        if key in wanted:
            targets[key] = "reviewed", r["symbol"], r["genes_by_hgnc"]
    other = {k for k in wanted - targets.keys() if k.startswith("UniProtKB:")}
    if other:
        for r in read("go-isoform.tsv.gz"):
            if r["taxon"] == "taxon:9606" and r["form"] in other:
                targets[r["form"]] = "goa_form", r["symbol"], ""
    genes = defaultdict(list)
    for r in read("genes.tsv.gz"):
        key = "ENSEMBL:" + r["gene_stable_id"]
        if key in wanted:
            genes[key].append(r)
    for key, matches in genes.items():
        targets[key] = ("gencode", joined(r["symbol"] for r in matches),
                        joined(r["gene_id"] for r in matches))
    for r in rna:
        key = "RNAcentral:" + r["accession"]
        if key in wanted:
            targets[key] = "goa_rna", r["symbol"], ""
    return targets


def arguments(group, relation):
    return re.findall(r"(?:^|,)" + relation + r"\(([^()]+)\)", group)


def claims(records, targets):
    first = {}
    for r in records:
        groups = r["extension"].split("|")
        for branch, group in enumerate(groups, 1):
            # Attach context only to inputs in this GAF extension branch.
            locations = arguments(group, "occurs_in")
            cl = joined(t for t in locations if t.startswith("CL:"))
            tissue = joined(t for t in locations if t.startswith("UBERON:"))
            part = joined(t for t in arguments(group, "part_of") if t in SILENCING)
            inputs = arguments(group, "has_input")
            for pos, key in enumerate(inputs, 1):
                if key not in targets:
                    continue
                pair = r["accession"] + "/" + key
                handle = f"GOA20261202.rna.{r['source_line']}.{branch}.{pos}"
                # A projected context can hide distinct GO qualifiers. Compare the
                # complete branch and evidence fields before marking repeats.
                identity = (pair, group, r["term"], r["relation"], r["evidence"],
                            r["reference"], r["with_from"], r["assigned_by"], r["date"])
                repeat_of = first.get(identity, "")
                first.setdefault(identity, handle)
                yield dict(
                    claim_id=handle, pair_id=pair, accession=r["accession"], mirna=r["symbol"],
                    target=key, source_line=r["source_line"], branch=branch, n_branches=len(groups),
                    input_index=pos, n_inputs=len(inputs), term=r["term"], relation=r["relation"],
                    category=CATEGORIES[r["term"]], part_of_silencing=part, cl_id=cl, uberon_id=tissue,
                    reference=r["reference"], evidence=r["evidence"], assigned_by=r["assigned_by"],
                    date=r["date"], repeat_of=repeat_of,
                )


def profile(rows):
    terms = {row["term"] for row in rows}
    if terms.intersection(BINDING):
        return "both" if terms.intersection(SILENCING) else "binding_mf"
    return "silencing_bp" if terms.intersection(SILENCING) else "expression_only"


def pair_rows(pairs, targets):
    for pair, rows in sorted(pairs.items()):
        r = rows[0]
        refs = {x["reference"] for x in rows}
        yield (pair, r["accession"], r["mirna"], r["target"], *targets[r["target"]],
               profile(rows), joined(x["category"] for x in rows), len(rows),
               len({x["source_line"] for x in rows}), sum(bool(x["repeat_of"]) for x in rows), len(refs),
               joined(refs), joined(x["evidence"] for x in rows))


def summary(rows):
    specific = {r["pair_id"] for r in rows if r["term"] not in EXPRESSION}
    all_pairs = {r["pair_id"] for r in rows}
    return (len(specific), len(all_pairs - specific), len({r["reference"] for r in rows}),
            len({r["source_line"] for r in rows}), len(rows))


def main():
    rna = [r for r in read("go-rna.tsv.gz") if r["taxon"] == "taxon:9606"
           and r["db"] == "RNAcentral" and r["accession"].endswith("_9606")]
    subjects = {r["accession"]: r["symbol"] for r in rna if r["type"] == "miRNA"}
    records = [r for r in rna if r["type"] == "miRNA" and r["term"] in CATEGORIES
               and "NOT" not in r["relation"].split("|") and r["evidence"] in EXPERIMENTAL
               and re.fullmatch(r"PMID:\d+", r["reference"])]
    wanted = {key for r in records for group in r["extension"].split("|")
              for key in arguments(group, "has_input")}
    targets = target_index(wanted, rna)
    rows = list(claims(records, targets))
    pairs, by_rna, by_cell = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in rows:
        pairs[r["pair_id"]].append(r)
        by_rna[r["accession"]].append(r)
        # A compound CL restriction stays intact as one group.
        by_cell[r["cl_id"]].append(r)

    write("mirna-claims.tsv.gz", " ".join(rows[0]), (r.values() for r in rows))
    write("mirna.tsv", "pair_id accession mirna target target_source target_label genes profile "
          "categories n_claims n_lines n_repeated n_references references evidence",
          pair_rows(pairs, targets))
    counts = "n_binding_or_silencing n_expression_only n_references n_lines n_claims"
    write("mirna-index.tsv", "accession mirna " + counts,
          ((key, name, *summary(by_rna[key])) for key, name in sorted(subjects.items())))
    contexts = {r["cl_id"]: r for name in ("contexts.tsv", "contexts-unconfirmed.tsv")
                for r in read(name)}
    cell_rows = []
    for cl, group in sorted(by_cell.items()):
        ids = cl.split("|") if cl else []
        label = "|".join(contexts.get(i, {}).get("label", "") for i in ids)
        scope = "|".join(contexts.get(i, {}).get("atlas_scope", "unplaced") for i in ids)
        cell_rows.append((cl, label, scope, len({r["accession"] for r in group}), *summary(group)))
    write("mirna-contexts.tsv", "cl_id label atlas_scope n_mirnas " + counts, cell_rows)


if __name__ == "__main__":
    main()
