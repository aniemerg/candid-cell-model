"""Extract published ecHumanGEM coefficients; no fitting or simulations.

Inputs are the pinned CC BY 4.0 ecModels MAT and Human-GEM MAT/ID tables.
No BRENDA database is queried; MAT sequence fields are not accessed or exported.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

from scipy.io import loadmat


EC_REVISION = "d0e2ebf0c440e81f777b069fd52af037e006ea3d"
HUMAN_REVISION = "142eb12c093b8c713967de3b3699e7a6d9196f13"
EXPECTED = {
    "ec_mat": "89f07e85d4d32ab37ded4e745dc9e327befb1c25ff7b135de0ddbb2e71ac217e",
    "human_mat": "168b2aad3cdb25a2ecebf04989ae683b570dcbf817afe2f22bb94705a2e4745d",
    "reactions": "935d69ab578183670155e4b4ee1346baa410f283ad9eeb6262519d8400fe8c90",
    "metabolites": "d8543d11b614f7373e2501461fcb444e429af9bb75e0c0d723c6292a21ca6433",
}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def index_table(path, key, aliases):
    index = defaultdict(set)
    with open(path) as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            for field in [key, *aliases]:
                for alias in row[field].split(";"):
                    if alias:
                        index[alias].add(row[key])
    return index


def text(value):
    return value if isinstance(value, str) else ""


def column(matrix, j):
    c = matrix[:, j:j + 1]
    return dict(zip(c.indices, c.data))


def alternatives(rule):
    """Return exact gene conjunctions from a gene AND/OR rule."""
    tokens = re.findall(r"ENSG\d+|and|or|\(|\)", rule)
    pos = 0

    def atom():
        nonlocal pos
        token = tokens[pos]
        pos += 1
        if token == "(":
            value = expression()
            if tokens[pos] != ")":
                raise ValueError("Unbalanced gene rule")
            pos += 1
            return value
        return {frozenset([token])}

    def conjunction():
        nonlocal pos
        value = atom()
        while pos < len(tokens) and tokens[pos] == "and":
            pos += 1
            rhs = atom()
            value = {left | right for left in value for right in rhs}
        return value

    def expression():
        nonlocal pos
        value = conjunction()
        while pos < len(tokens) and tokens[pos] == "or":
            pos += 1
            value |= conjunction()
        return value

    if not tokens:
        return set()
    result = expression()
    if pos != len(tokens):
        raise ValueError("Unexpected gene rule")
    return result


def extract(args):
    for name, expected in EXPECTED.items():
        if digest(getattr(args, name)) != expected:
            raise ValueError("Input differs from pinned source: " + name)
    ec = loadmat(args.ec_mat, simplify_cells=True)["ecModel"]
    human = loadmat(args.human_mat, simplify_cells=True)["humanGEM"]
    es, hs = ec["S"].tocsc(), human["S"].tocsc()
    rxn_index = index_table(args.reactions, "rxns", ["rxnHMR2ID", "rxnRecon3DID", "rxnRetired"])
    met_index = index_table(args.metabolites, "mets", ["metHMR2ID", "metRetired"])
    target_columns = {rid: i for i, rid in enumerate(human["rxns"])}
    source_columns = {rid: i for i, rid in enumerate(ec["rxns"])}
    enzyme_info = dict(zip(ec["enzymes"], zip(ec["enzGenes"], ec["MWs"])))
    target_symbols = dict(zip(human["genes"], human["geneShortNames"]))
    target_alternatives = {rid: alternatives(text(human["grRules"][i]))
                           for rid, i in target_columns.items()}
    rows = []
    statuses = Counter()
    for j, rid in enumerate(ec["rxns"]):
        coefficients = column(es, j)
        enzyme_coefficients = [(i, v) for i, v in coefficients.items()
                               if ec["mets"][i].startswith("prot_") and v < 0]
        if not enzyme_coefficients:
            continue
        directional = re.sub(r"No\d+$", "", rid)
        old_base = re.sub(r"_REV$", "", directional)
        candidates = sorted(rxn_index.get(old_base, set()))
        target = candidates[0] if len(candidates) == 1 else ""
        arm = "arm_" + directional
        if arm in source_columns:
            for i, v in column(es, source_columns[arm]).items():
                coefficients[i] = coefficients.get(i, 0) + v
        mapped = defaultdict(float)
        unresolved = []
        for i, v in coefficients.items():
            old_met = ec["mets"][i]
            if abs(v) < 1e-12 or old_met.startswith("prot_"):
                continue
            aliases = met_index.get(old_met, set())
            if len(aliases) == 1:
                mapped[next(iter(aliases))] += float(v)
            else:
                unresolved.append(old_met)
        mapped = {m: v for m, v in mapped.items() if abs(v) > 1e-12}
        scale = None
        if not target:
            status = "unmapped_reaction" if not candidates else "ambiguous_reaction"
        elif unresolved:
            status = "unmapped_metabolite"
        else:
            expected = {human["mets"][i]: float(v) for i, v in column(hs, target_columns[target]).items()}
            if expected.keys() == mapped.keys() and expected:
                ratios = [mapped[m] / expected[m] for m in expected]
                if all(math.isclose(r, ratios[0], rel_tol=1e-7, abs_tol=1e-9) for r in ratios):
                    scale = ratios[0]
            status = "stoichiometry_match" if scale is not None else "stoichiometry_changed"
        target_genes = set(re.findall(r"ENSG\d+", text(human["grRules"][target_columns[target]]))) if target else set()
        source_gene_set = set(re.findall(r"ENSG\d+", text(ec["grRules"][j])))
        gene_rule_subset = bool(source_gene_set) and source_gene_set <= target_genes
        gene_variant_match = frozenset(source_gene_set) in target_alternatives.get(target, set())
        for i, coefficient in enzyme_coefficients:
            accession = ec["mets"][i][5:]
            gene, mw = enzyme_info[accession]
            supported = gene in target_genes and gene_variant_match
            row_status = status
            if status == "stoichiometry_match":
                row_status = "transferable" if supported else "gene_rule_changed"
            kh = -1.0 / float(coefficient)
            row = {
                "source_reaction": rid, "source_base_reaction": old_base,
                "source_column_0": j, "source_enzyme_row_0": i,
                "source_arm": arm if arm in source_columns else "",
                "uniprot": accession, "ensembl": gene,
                "symbol": target_symbols.get(gene, ""),
                "source_ec": text(ec["eccodes"][j]),
                "source_gene_rule": text(ec["grRules"][j]),
                "source_enzyme_coefficient": format(float(coefficient), ".17g"),
                "source_kcat_h_inv": format(kh, ".12g"),
                "source_kcat_s_inv": format(kh / 3600, ".12g"),
                "source_mw_g_per_mmol": format(float(mw), ".12g"),
                "target_reaction": target,
                "target_candidates": ";".join(candidates),
                "target_direction": "" if scale is None else (1 if scale > 0 else -1),
                "stoichiometry_scale": "" if scale is None else format(abs(scale), ".12g"),
                "target_kcat_s_inv": "" if scale is None else format(abs(scale) * kh / 3600, ".12g"),
                "gene_rule_subset": int(gene_rule_subset),
                "gene_variant_exact_match": int(gene_variant_match),
                "source_complex_subunits": len(enzyme_coefficients),
                "status": row_status,
            }
            rows.append(row)
            statuses[row_status] += 1
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "ecmodel_assignments.csv.gz", "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as zipped:
            with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
    usable = [r for r in rows if r["status"] == "transferable"]
    summary = {
        "source_revision": EC_REVISION, "source_model_id": ec["id"],
        "target_revision": HUMAN_REVISION, "target_version": text(human["version"]),
        "input_sha256": {name: digest(getattr(args, name)) for name in ["ec_mat", "human_mat", "reactions", "metabolites"]},
        "source_reactions": len(ec["rxns"]), "source_enzymes": len(ec["enzymes"]),
        "source_assignment_rows": len(rows), "statuses": dict(statuses),
        "transferable_rows": len(usable),
        "transferable_target_reactions": len({r["target_reaction"] for r in usable}),
        "transferable_genes": len({r["ensembl"] for r in usable}),
        "transferable_uniprot": len({r["uniprot"] for r in usable}),
        "provenance_level": "published_model_assignment; original assay PMID and GECKO matching tier absent from MAT",
        "license": "CC-BY-4.0; ecModels and Human-GEM contributors",
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["ec-mat", "human-mat", "reactions", "metabolites", "output"]:
        parser.add_argument("--" + arg, required=True)
    extract(parser.parse_args())
