"""Inventory the two QTRT routes using pinned source text and frozen HeLa data."""

import argparse
import ast
import csv
import gzip
import json
from pathlib import Path
from subprocess import run


REVISION = "f714613a2f4d08c0774b0870f6f908d2ee0d08c2"
ROOT = Path(__file__).resolve().parents[3]
GENES = ("QTRT1", "QTRT2")
CONTRIBUTION = "runs/contributions/l06_queuine.py"
SUPPLY = "runs/expression_sources.py"
TRANSCRIPTS = "runs/transcript_parameters.py"
PRODUCTION = "runs/transcript_production.py"
ELONGATION = "runs/elongation_parameters.py"
CODONS = "calibration/hela/data/codon_use/counts.csv.gz"
FOLDING = "runs/hela/qtrt.py"
TRANSIT = "runs/hela/qtrt_rna.py"
CELL = "runs/hela/cell.py"
EXPRESSION = "runs/hela/expression.py"


def _name(node):
    return node.id if isinstance(node, ast.Name) else None


def _constant(node):
    return node.value if isinstance(node, ast.Constant) else None


def _assignment(scope, label):
    for node in scope.body:
        targets = node.targets if isinstance(node, ast.Assign) else [getattr(node, "target", None)]
        if any(_name(target) == label for target in targets):
            return node.value
    return None


def _definition(scope, label):
    return next(node for node in scope.body if getattr(node, "name", None) == label)


def _reference(path, node):
    return f"{path}#L{node.lineno}" if node is not None else None


def _selector(node):
    if not isinstance(node, ast.Call) or _name(node.func) != "frozenset" or node.keywords:
        return None
    if not node.args:
        return []
    if len(node.args) == 1 and isinstance(node.args[0], (ast.Set, ast.List, ast.Tuple)):
        entries = [_constant(item) for item in node.args[0].elts]
        if all(isinstance(item, str) for item in entries):
            return sorted(entries)
    return None


def _rows(table, fields):
    if not isinstance(table, ast.Dict):
        return {}
    return {
        _constant(key): (key, dict(zip(fields, map(_constant, value.elts))))
        for key, value in zip(table.keys, table.values, strict=True)
        if isinstance(key, ast.Constant) and isinstance(value, ast.Tuple)
    }


def _synthesis(tree, protein):
    """Recognize the contribution's literal synthesis over a tuple of subunits."""
    for node in ast.walk(tree):
        if not isinstance(node, ast.GeneratorExp) or len(node.generators) != 2:
            continue
        subunits, parts = node.generators
        if not (
            isinstance(subunits.iter, ast.Tuple)
            and isinstance(parts.iter, ast.Tuple)
            and protein in map(_name, subunits.iter.elts)
        ):
            continue
        for call in parts.iter.elts:
            if (
                isinstance(call, ast.Call)
                and _name(call.func) == "synthesis"
                and len(call.args) >= 2
                and _name(call.args[0]) == _name(subunits.target)
            ):
                rate = call.args[1]
                if (
                    isinstance(rate, ast.BinOp)
                    and isinstance(rate.op, ast.Div)
                    and _name(rate.right) == "T"
                    and isinstance(rate.left, ast.BinOp)
                    and isinstance(rate.left.op, ast.Mult)
                    and _name(rate.left.right) == "U"
                ):
                    return _constant(rate.left.left), _reference(CONTRIBUTION, call)
    return None, None


def _delivery_requests(tree):
    for call in ast.walk(tree):
        if (
            isinstance(call, ast.Call)
            and isinstance(call.func, ast.Attribute)
            and _name(call.func.value) == "expression_sources"
            and call.func.attr == "replace_supply"
            and len(call.args) >= 3
        ):
            options = {kw.arg: _constant(kw.value) for kw in call.keywords}
            yield _constant(call.args[1]), (_name(call.args[2]), options, call)


def _codon_rows(accessions):
    with gzip.open(ROOT / CODONS, "rt", newline="", encoding="utf-8") as stream:
        rows = csv.DictReader(stream)
        for row in rows:
            if row["accession"] in accessions:
                identity = {
                    key: row[key] or None for key in ("accession", "mapping", "canonical_identity")
                }
                counts = {
                    key: int(row[key]) if row[key] else None
                    for key in ("translated_aa", "cds_nt_including_stop")
                }
                yield (
                    row["accession"],
                    dict(
                        source=f"{CODONS}#L{rows.line_num}",
                        transcript=row["mane_transcript"] or None,
                        protein=row["refseq_protein"] or None,
                        **identity,
                        **counts,
                    ),
                )


def _compare(first, second):
    return first == second if first is not None and second is not None else None


def inventory(boundless, output):
    """Write a static source inventory to a fresh directory and return its path."""

    def pinned(path):
        blob = run(
            ["git", "-C", str(boundless), "show", f"{REVISION}:{path}"],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        return ast.parse(blob, filename=path)

    contribution, supply, loci, elongation, production = map(
        pinned, (CONTRIBUTION, SUPPLY, TRANSCRIPTS, ELONGATION, PRODUCTION)
    )
    requests = dict(_delivery_requests(contribution))
    transcripts = _rows(
        _assignment(loci, "LOCI"),
        (
            "transcript",
            "span_nt",
            "exons",
            "exonic_nt",
            "velocity_kb_min",
            "elongation_stages",
            "pause_per_T",
            "processing_mode",
            "processing_per_T",
            "export_mode",
            "passage_per_T",
            "terminal_nt",
        ),
    )
    lengths = _rows(
        _assignment(elongation, "PARAMETERS"), ("aa", "assigned_speed", "accession", "transcript")
    )
    detailed = _selector(_assignment(supply, "DETAILED"))
    hepatocyte = _selector(_assignment(supply, "HEPATOCYTE"))
    use_length = _selector(_assignment(elongation, "USE_LENGTH"))
    scale = _constant(_assignment(elongation, "SCALE"))
    fallback = next(
        (n for n in _definition(supply, "replace_supply").body if isinstance(n, ast.If)), None
    )
    completion = _definition(elongation, "completion")
    codons = dict(
        _codon_rows({lengths.get(gene, (None, {}))[1].get("accession") for gene in GENES})
    )

    folding, transit, cell, expression = (
        ast.parse((ROOT / path).read_text(encoding="utf-8"), filename=path)
        for path in (FOLDING, TRANSIT, CELL, EXPRESSION)
    )
    fold_rate = _assignment(folding, "BOUNDLESS_FOLDING_H")
    span, terminal = (_assignment(transit, key) for key in ("SPAN_NT", "TERMINAL_NT"))
    velocity = next(
        n
        for n in ast.walk(expression)
        if isinstance(n, ast.Assign)
        and any(
            isinstance(t, ast.Attribute) and _name(t.value) == "self" and t.attr == "velocity"
            for t in n.targets
        )
    )
    ready2 = next(
        n for n in ast.walk(cell) if isinstance(n, ast.keyword) and n.arg == "QTRT2_ready_u_h"
    )
    config = _definition(cell, "CellConfig")
    port_rna = _assignment(config, "qtrt_rna")
    port_folding = _assignment(_definition(folding, "QtrtDelivery"), "folding_h")

    genes = []
    for i, gene in enumerate(GENES):
        tx_node, tx = transcripts.get(gene, (None, {}))
        length_node, length = lengths.get(gene, (None, {}))
        protein, options, call = requests.get(gene, (None, {}, None))
        nominal, nominal_source = _synthesis(contribution, protein) if protein else (None, None)
        length_selected = gene in use_length and bool(length) if use_length is not None else None
        explicit_completion = (
            ("length based" if length_selected else "1/T") if length_selected is not None else None
        )
        selected_supply = selected_delivery = selected_completion = None
        if None not in (nominal, detailed, hepatocyte) and fallback is not None:
            if nominal == 0 or gene in detailed or gene in hepatocyte:
                selected_supply, selected_delivery = "explicit expression", options.get("route")
                selected_completion = explicit_completion
            else:
                selected_supply = selected_delivery = "original synthesis"
                selected_completion = "none in original synthesis"
        codon = codons.get(length.get("accession"), {})
        local_span = (
            _constant(span.elts[i]) if isinstance(span, ast.Tuple) and i < len(span.elts) else None
        )
        local_terminal = (
            _constant(terminal.elts[i])
            if isinstance(terminal, ast.Tuple) and i < len(terminal.elts)
            else None
        )
        genes.append(
            dict(
                gene=gene,
                boundless=dict(
                    locus=dict(source=_reference(TRANSCRIPTS, tx_node), **tx),
                    length=dict(source=_reference(ELONGATION, length_node), **length),
                    requested_delivery=options.get("route"),
                    existing_message_requested=options.get("existing_message"),
                    request_source=_reference(CONTRIBUTION, call),
                    nominal_source=nominal_source,
                    nominal_U_per_T=nominal,
                    selected_supply=selected_supply,
                    selected_delivery=selected_delivery,
                    length_selection_enabled=length_selected,
                    completion_if_explicit=explicit_completion,
                    selected_completion=selected_completion,
                ),
                hela=dict(
                    frozen_codon_mapping=codon,
                    span_nt=local_span,
                    terminal_nt=local_terminal,
                    span_source=_reference(TRANSIT, span),
                    terminal_source=_reference(TRANSIT, terminal),
                    optional_folding_h=_constant(fold_rate) if gene == "QTRT1" else None,
                    delivery_source=_reference(FOLDING, fold_rate)
                    if gene == "QTRT1"
                    else _reference(CELL, ready2),
                    immediate_ready_rule=ast.unparse(ready2.value) if gene == "QTRT2" else None,
                ),
                matches=dict(
                    boundless_transcript_records=_compare(
                        tx.get("transcript"), length.get("transcript")
                    ),
                    accession_vs_hela=_compare(length.get("accession"), codon.get("accession")),
                    transcript_vs_hela=_compare(tx.get("transcript"), codon.get("transcript")),
                    residues_vs_hela=_compare(length.get("aa"), codon.get("translated_aa")),
                    span_vs_hela=_compare(tx.get("span_nt"), local_span),
                    terminal_vs_hela=_compare(tx.get("terminal_nt"), local_terminal),
                ),
            )
        )

    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    path = output / "source_inventory.json"
    path.write_text(
        json.dumps(
            dict(
                boundless_revision=REVISION,
                method="Pinned git blobs and local source parsed as text. Null is unknown or inapplicable.",
                boundless_defaults=dict(
                    detailed=detailed,
                    detailed_source=_reference(SUPPLY, _assignment(supply, "DETAILED")),
                    hepatocyte=hepatocyte,
                    hepatocyte_source=_reference(SUPPLY, _assignment(supply, "HEPATOCYTE")),
                    use_length=use_length,
                    use_length_source=_reference(ELONGATION, _assignment(elongation, "USE_LENGTH")),
                    scale=scale,
                    fallback_source=_reference(SUPPLY, fallback),
                    completion_source=_reference(ELONGATION, completion),
                    delivery_speed_source=_reference(
                        SUPPLY, _assignment(_definition(supply, "Delivery"), "speed")
                    ),
                    message_route_source=_reference(SUPPLY, _definition(supply, "message_path")),
                    nuclear_locus_source=_reference(PRODUCTION, _definition(production, "locus")),
                ),
                hela_rules=dict(
                    length_based_velocity=ast.unparse(velocity),
                    velocity_source=_reference(EXPRESSION, velocity),
                    default_transit=ast.unparse(port_rna),
                    transit_source=_reference(CELL, port_rna),
                    default_folding_rate_setting=ast.unparse(port_folding),
                    default_folding_source=_reference(FOLDING, port_folding),
                ),
                genes=genes,
            ),
            indent=2,
            allow_nan=False,
        )
        + "\n",
        encoding="utf-8",
    )
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--boundless",
        type=Path,
        required=True,
        help="Local Boundless checkout with the pinned commit",
    )
    parser.add_argument(
        "--output", type=Path, required=True, help="New directory for source_inventory.json"
    )
    arguments = parser.parse_args()
    print(inventory(arguments.boundless, arguments.output))
