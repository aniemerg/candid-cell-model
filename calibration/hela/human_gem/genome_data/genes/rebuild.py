"""Map pinned Human-GEM genes to frozen HeLa protein accessions."""

import argparse
import csv
import gzip
import hashlib
import io
from collections import Counter, defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
FROZEN = HERE.parents[2] / "frozen/turnover/maintenance.csv.gz"
SOURCE_DIGEST = "fef873bc00b86b254ee3ecd72270c52be7f2e5ba4dc8b8e2ce44f40462be74ab"
MAT_DIGEST = "168b2aad3cdb25a2ecebf04989ae683b570dcbf817afe2f22bb94705a2e4745d"
FROZEN_DIGEST = "734da5ec1965635b572e640483a31838583fed1a7efd6aea2802e723d246a0c3"
FIELDS = (
    "ensembl", "symbol", "accession", "match", "upstream_uniprot", "direct_candidates",
    "symbol_candidates", "competing_ensembl", "frozen_gene", "symbol_evidence",
)


def checked_bytes(path, expected):
    data = path.read_bytes()
    observed = hashlib.sha256(data).hexdigest()
    if observed != expected:
        raise ValueError(f"Unexpected source digest for {path.name}: {observed}")
    return data


def tokens(value):
    return {part.strip() for part in value.split(";") if part.strip()}


def matched_rows(upstream, frozen):
    host_symbols = defaultdict(set)
    for accession, label in frozen.items():
        for symbol in tokens(label):
            host_symbols[symbol].add(accession)

    direct_claims = defaultdict(set)
    proxy_claims = defaultdict(set)
    evidence = {}
    for ensembl, row in upstream.items():
        direct = tokens(row["geneUniProtID"]) & frozen.keys()
        proxy = host_symbols[row["geneSymbols"]]
        evidence[ensembl] = direct, proxy
        claims = direct_claims if direct else proxy_claims
        for accession in direct or proxy:
            claims[accession].add(ensembl)

    for ensembl, row in sorted(upstream.items()):
        symbol = row["geneSymbols"]
        direct, proxy = evidence[ensembl]
        candidates = direct or proxy
        competitors = set().union(*(direct_claims[acc] or proxy_claims[acc] for acc in candidates))
        competitors.discard(ensembl)
        accession = ""
        if not candidates:
            match = "missing"
        elif len(candidates) > 1:
            match = "ambiguous_uniprot" if direct else "ambiguous_symbol"
        elif competitors:
            match = "shared_frozen_accession"
        else:
            candidate = next(iter(candidates))
            if len(tokens(frozen[candidate])) > 1:
                match = "ambiguous_frozen_group"
            else:
                accession = candidate
                match = "uniprot_exact" if direct else "symbol_proxy"

        host_gene = frozen[accession] if accession else ""
        symbol_evidence = ""
        if host_gene == symbol:
            symbol_evidence = "exact"
        elif host_gene in tokens(row["geneAliases"]):
            symbol_evidence = "upstream_alias"
        elif accession:
            symbol_evidence = "different"
        yield dict(
            ensembl=ensembl, symbol=symbol, accession=accession, match=match,
            upstream_uniprot=row["geneUniProtID"], direct_candidates=";".join(sorted(direct)),
            symbol_candidates=";".join(sorted(proxy)), competing_ensembl=";".join(sorted(competitors)),
            frozen_gene=host_gene, symbol_evidence=symbol_evidence,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genes", required=True, type=Path, help="pinned upstream model/genes.tsv")
    parser.add_argument("--mat", type=Path, help="optionally verify annotated genes against the MAT with scipy")
    args = parser.parse_args()

    source = checked_bytes(args.genes, SOURCE_DIGEST).decode("utf-8-sig")
    source_rows = list(csv.DictReader(io.StringIO(source), delimiter="\t"))
    upstream = {row["genes"]: row for row in source_rows}
    if len(upstream) != len(source_rows) or len(upstream) != 2859:
        raise ValueError("Expected 2,859 distinct upstream Ensembl genes")
    if args.mat:
        from scipy.io import loadmat

        model = loadmat(io.BytesIO(checked_bytes(args.mat, MAT_DIGEST)), simplify_cells=True)["humanGEM"]
        annotated = dict(zip(model["genes"], model["geneShortNames"], strict=True))
        if annotated != {key: row["geneSymbols"] for key, row in upstream.items()}:
            raise ValueError("The MAT and TSV gene/symbol pairs disagree")

    host_data = gzip.decompress(checked_bytes(FROZEN, FROZEN_DIGEST)).decode("utf-8")
    host_rows = list(csv.DictReader(io.StringIO(host_data)))
    frozen = {row["accession"]: row["gene"] for row in host_rows}
    if len(frozen) != len(host_rows) or len(frozen) != 10473:
        raise ValueError("Expected 10,473 distinct frozen HeLa accessions")
    rows = list(matched_rows(upstream, frozen))
    assigned = [row["accession"] for row in rows if row["accession"]]
    if len(set(assigned)) != len(assigned):
        raise ValueError("Two upstream genes were assigned the same frozen accession")
    with (HERE / "mapping.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for match, count in sorted(Counter(row["match"] for row in rows).items()):
        print(f"{match}: {count}")


if __name__ == "__main__":
    main()
