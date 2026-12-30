"""Index donor expression and assembly against frozen HeLa chain and RNA inputs.

The cell reads only promoted.tsv. Regenerate it by parsing checked-in donor
source and parameter tables as data, without importing any donor module:

    python -m runs.hela.promotion
    python -m runs.hela.promotion --installed /path/to/state/installed

The optional supplemental indexes contribute assignment IDs and relative
file references. A source reference supports a candidate for explicit
expression. Only unambiguous stage declarations produce delivery or
homomer bindings. Rate values remain in donor U and T.
"""

import argparse
import ast
from collections import defaultdict
import csv
from dataclasses import asdict, dataclass, replace
from functools import cache
import gzip
import json
import math
from pathlib import Path
import re
from typing import Iterable, Literal


ROOT = Path(__file__).resolve().parents[2]
TABLE = Path(__file__).with_name("promoted.tsv")
Status = Literal["extra", "named", "excluded", "blocked"]
Stage = Literal[
    "fold", "mature", "matrix_entry", "nuclear_entry", "peroxisome_entry",
    "lysosome_entry", "er_entry", "membrane_entry", "entry",
]
AssemblyStep = tuple[int, int, int]


@dataclass(frozen=True)
class Delivery:
    location: str
    route: str
    product: str
    stages: tuple[Stage, ...]
    rates_per_t: tuple[float, ...]
    source: str
    carrier: str = ""
    rate_basis: str = "donor_relative"


@dataclass(frozen=True)
class Homomer:
    location: str
    product: str
    steps: tuple[AssemblyStep, ...]
    particles: bool
    association_per_u_t: float
    dissociation_per_t: float
    occupancy_per_u: float
    loss_per_t: float
    source: str

    @property
    def copies(self) -> int:
        return self.steps[-1][2]


@dataclass(frozen=True)
class RNAFallback:
    fraction: float
    loss_h_inv: float
    expression_source: str
    identity_source: str
    loss_source: str


@dataclass(frozen=True)
class Promotion:
    gene: str
    accession: str
    status: Status
    reason: str
    sources: tuple[str, ...]
    loc_declaration: str
    turnover_status: str
    rna_loss_status: str
    template_prior: bool
    delivery: Delivery | None
    homomer: Homomer | None
    notes: tuple[str, ...]
    rna_fallback: RNAFallback | None = None


@cache
def bindings() -> dict[str, Promotion]:
    """Return traced candidates keyed by HeLa gene symbol."""
    answer = {}
    with TABLE.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            for key in ("sources", "notes"):
                row[key] = tuple(json.loads(row[key]))
            row["template_prior"] = row["template_prior"] == "1"
            delivery = json.loads(row["delivery"])
            if delivery is not None:
                delivery["stages"] = tuple(delivery["stages"])
                delivery["rates_per_t"] = tuple(delivery["rates_per_t"])
            row["delivery"] = Delivery(**delivery) if delivery is not None else None
            homomer = json.loads(row["homomer"])
            if homomer is not None:
                homomer["steps"] = tuple(tuple(step) for step in homomer["steps"])
            row["homomer"] = Homomer(**homomer) if homomer is not None else None
            fallback = json.loads(row.get("rna_fallback", "null"))
            row["rna_fallback"] = RNAFallback(**fallback) if fallback is not None else None
            entry = Promotion(**row)
            if entry.gene in answer:
                raise ValueError(f"Duplicate promotion row for {entry.gene}")
            answer[entry.gene] = entry
    return answer


def extras(already_named: Iterable[tuple[str, str]] = ()) -> tuple[tuple[str, str], ...]:
    """Supply one additional HeLa Program cohort per exact accession."""
    reserved = dict(already_named)
    accessions = set(reserved.values())
    return tuple(
        (row.gene, row.accession) for row in bindings().values()
        if row.status == "extra" and row.gene not in reserved and row.accession not in accessions
    )


def assemblies() -> dict[str, Homomer]:
    """Return resolved homomers for both existing and additional HeLa cohorts."""
    return {
        gene: row.homomer for gene, row in bindings().items()
        if row.homomer is not None and row.status in ("extra", "named")
    }


def deliveries() -> dict[str, Delivery]:
    """Return resolved delivery layouts for both existing and added cohorts."""
    return {
        gene: row.delivery for gene, row in bindings().items()
        if row.delivery is not None and row.status in ("extra", "named")
    }


def fallback_template(gene: str, total_mrna: float) -> dict[str, float] | None:
    """Return an independently matched ENCODE scenario for a missing baseline stock."""
    row = bindings().get(gene)
    if row is None or row.status not in ("extra", "named") or row.rna_fallback is None:
        return None
    if not math.isfinite(total_mrna) or total_mrna < 0:
        raise ValueError("Expected a finite nonnegative mRNA budget")
    return {
        "total_templates": total_mrna * row.rna_fallback.fraction,
        "loss_h_inv": row.rna_fallback.loss_h_inv,
    }


def _assignments(tree):
    result = {}
    for statement in tree.body:
        target = (
            statement.targets[0] if isinstance(statement, ast.Assign) and len(statement.targets) == 1
            else statement.target if isinstance(statement, ast.AnnAssign) else None
        )
        if isinstance(target, ast.Name):
            result[target.id] = statement.value
    return result


def _source_table(root, relative, name):
    node = _assignments(ast.parse((root / relative).read_text(encoding="utf-8")))[name]
    return node.lineno, ast.literal_eval(node)


def _dict_arguments(root, relative, name):
    assignments = _assignments(ast.parse((root / relative).read_text(encoding="utf-8")))
    return {
        kw.arg: ast.literal_eval(kw.value)
        for node in ast.walk(assignments[name])
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "dict"
        for kw in node.keywords
    }


def _named_cohorts(root):
    cohorts = _dict_arguments(root, "runs/hela/context.py", "ID")
    for name in ("EXTRA", "EXTENDED"):
        cohorts.update(_dict_arguments(root, "runs/hela/metabolism.py", name))
    return cohorts


def _groups(frozen, filename, key):
    result = defaultdict(list)
    with gzip.open(frozen / filename, "rt", newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            result[row[key]].append(row)
    return result


TOKEN = re.compile(r"\b[A-Z0-9][A-Z0-9-]+\b")
# A source can call SLC11A2 "DMT1" throughout while citing P49281.
# Match isolated canonical accessions, including OPM pairs. Never trim
# an explicit isoform or a processed-chain identifier into its parent.
ACCESSION = re.compile(
    r"(?<![A-Za-z0-9])([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"
    r"(?![A-Za-z0-9]|-\d|-PRO_)"
)
RIBOSOMAL = re.compile(r"RP[LS](?:P)?\d+[A-Z]?")
STOCK_TOKEN = re.compile(r"[a-z][a-z0-9]+")
COMPARTMENTS = {
    "cytosol": "cytosol", "matrix": "mitochondrial_matrix", "nucleus": "nucleus",
    "peroxisome": "peroxisome", "lysosome": "lysosome", "er": "er",
    "membrane": "membrane", "golgi": "golgi",
}
ENTRY = {
    "mitochondrial_matrix": "matrix_entry", "nucleus": "nuclear_entry",
    "peroxisome": "peroxisome_entry", "lysosome": "lysosome_entry",
    "er": "er_entry", "membrane": "membrane_entry",
}
SOURCE_ROUTES = {
    "rapid": "direct", "folding": "fold", "matrix": "entry", "nuclear": "entry",
    "matrix_folding": "entry_mature", "nuclear_folding": "fold_entry",
}


def _installed(root, directory):
    genes = defaultdict(set)
    files = defaultdict(set)
    if directory is None:
        return genes, files
    for path in sorted(directory.glob("*-index.json")):
        for record in json.loads(path.read_text(encoding="utf-8")):
            label = record["id"]
            for file in record.get("files", ()):
                relative = Path(file)
                if relative.is_absolute() or ".." in relative.parts or not (root / relative).is_file():
                    continue
                for gene in record.get("genes", ()):
                    files[relative.as_posix()].add(gene)
                    genes[gene].add(f"{label}@{relative.as_posix()}")
    return genes, files


def _literal(node, default=None):
    try:
        return ast.literal_eval(node)
    except (ValueError, TypeError, SyntaxError):
        return default


def _name(node):
    return ast.unparse(node) if node is not None else ""


def _arg(call, pos, key):
    return next((kw.value for kw in call.keywords if kw.arg == key),
                call.args[pos] if pos < len(call.args) else None)


def _imports(tree):
    names = {}
    for statement in tree.body:
        if isinstance(statement, ast.ImportFrom) and statement.module:
            for imported in statement.names:
                names[imported.asname or imported.name] = statement.module + "." + imported.name
    return names


def _callee(call, imports):
    first, *rest = _name(call.func).split(".", 1)
    return ".".join((imports.get(first, first), *rest))


def _dimension(node, names, seen=()):
    """Read literal donor rates with explicit U and T dimensions."""
    if isinstance(node, ast.Constant) and type(node.value) in (int, float):
        return float(node.value), 0, 0
    if isinstance(node, ast.Name) and node.id in ("U", "T"):
        return 1.0, int(node.id == "U"), int(node.id == "T")
    if isinstance(node, ast.Name) and node.id in names and node.id not in seen:
        return _dimension(names[node.id], names, (*seen, node.id))
    if isinstance(node, ast.BinOp):
        left, u1, t1 = _dimension(node.left, names, seen)
        right, u2, t2 = _dimension(node.right, names, seen)
        if isinstance(node.op, ast.Mult):
            return left * right, u1 + u2, t1 + t2
        if isinstance(node.op, ast.Div):
            return left / right, u1 - u2, t1 - t2
    raise ValueError("expected a literal rate in donor U and T")


def _rate(node, u, t, names=None):
    value, actual_u, actual_t = _dimension(node, {} if names is None else names)
    if (u, t) != (actual_u, actual_t) or not math.isfinite(value) or value < 0:
        raise ValueError("unsupported rate dimensions")
    return value


def _source_gene(text, gene, accession):
    # Generated homomer evidence identifies the exact UniProt accession.
    # Restrict explicit identity validation to the source call rather than
    # unrelated gene mentions elsewhere in a contribution.
    pattern = r"\b(?:UniProt(?:KB)?\s+(?:\d{4}_\d{2}\s+)?)([A-Z][A-Z0-9]{5,9})\b"
    stated = set(re.findall(pattern, text or ""))
    if stated and accession and accession not in stated:
        raise ValueError(f"donor UniProt {','.join(sorted(stated))} differs from HeLa {accession} for {gene}")


def _location(node):
    label = _literal(node, _name(node))
    return COMPARTMENTS.get(label, label) if isinstance(label, str) else _name(node)


def _stocks(assignments):
    result = {}
    for name, call in assignments.items():
        if not isinstance(call, ast.Call):
            continue
        function = _name(call.func)
        if function == "cell.stock" and len(call.args) >= 2:
            location = _location(call.args[0])
            key = _literal(call.args[1])
        elif function == "golgi_stock" and call.args:
            location = "golgi"
            key = _literal(call.args[0])
        else:
            continue
        if isinstance(key, str):
            result[name] = (location, key)
    return result


def _delivery(route, location, product, source, carrier="", rates=()):
    route = SOURCE_ROUTES.get(route, route)
    entry = ENTRY.get(location, "entry")
    stages = {
        "direct": (), "fold": ("fold",), "entry": (entry,),
        "fold_entry": ("fold", entry), "entry_mature": (entry, "mature"),
    }.get(route)
    if stages is None:
        raise ValueError(f"unclassified delivery route {route}")
    rate_basis = "effective_carrier_wait" if carrier else "donor_relative"
    return Delivery(location, route, product, stages, rates or (1.0,) * len(stages),
                    source, carrier, rate_basis)


def _generic_homomer(call, function, source, accession, stocks, names, doc):
    bridge = function == "runs.bridge_supply.assemble_supply"
    gene = _literal(_arg(call, int(bridge), "gene"))
    location = _location(_arg(call, 3 if bridge else 1, "location"))
    product = _name(_arg(call, 2, "active"))
    steps = tuple(tuple(step) for step in _literal(_arg(call, 4 if bridge else 3, "steps"), ()))
    particles = False if bridge else _literal(_arg(call, 99, "particles"))
    available = {1}
    for left, right, new in steps:
        if left not in available or right not in available or left + right != new or new in available:
            raise ValueError("invalid or unresolved homomer path")
        available.add(new)
    if not steps or type(particles) is not bool or not location or not product:
        raise ValueError("incomplete homomer declaration")
    evidence = _arg(call, 99, "source")
    _source_gene(doc if _name(evidence) == "__doc__" else _literal(evidence, ""), gene, accession)
    return Homomer(
        location, stocks.get(product, ("", product))[1], steps, particles,
        _rate(_arg(call, 99, "association"), -1, -1, names),
        _rate(_arg(call, 99, "dissociation"), 0, -1, names),
        _rate(_arg(call, 99, "occupancy"), -1, 0, names),
        _rate(_arg(call, 99, "loss"), 0, -1, names), source,
    )


HOMOMER_CALLS = {"runs.oligomerization.homomer", "runs.bridge_supply.assemble_supply"}
DELIVERY_CALLS = {
    "runs.expression_sources.supply", "runs.expression_sources.replace_supply",
    "runs.delivery_sources.replace_supply", "runs.bridge_supply.assemble_supply",
}


@cache
def _imported_stock(root, qualified):
    module, _, name = qualified.rpartition(".")
    if not module.startswith("runs.contributions."):
        return "", name
    path = root / (module.replace(".", "/") + ".py")
    if path.is_file():
        tree = ast.parse(path.read_text(encoding="utf-8"))
        return _stocks(_assignments(tree)).get(name, ("", name))
    return "", name


def _delivery_call(call, function, source, gene, stock, matrix_precursors, carriers):
    route = _literal(_arg(call, 99, "route"))
    product = _name(_arg(call, 1 if function.endswith(".supply") else 2, "protein"))
    location, key = stock(product)
    if function == "runs.bridge_supply.assemble_supply":
        location = _location(_arg(call, 3, "location"))
    if function == "runs.delivery_sources.replace_supply":
        location = _location(_arg(call, 99, "location"))
    if route in ("matrix", "matrix_folding"):
        location = "mitochondrial_matrix"
    elif route in ("nuclear", "nuclear_folding"):
        location = "nucleus"
    elif not location and route in ("rapid", "folding", "direct", "fold"):
        location = "cytosol"
    location = COMPARTMENTS.get(location, location)
    carrier = ""
    if location == "mitochondrial_matrix" and (
        _literal(_arg(call, 99, "precursor")) is True
        or route in ("matrix", "matrix_folding") and gene in matrix_precursors
    ):
        carrier = "TOM/TIM23-PAM/MPP"
    if location == "nucleus" and route in ("nuclear", "nuclear_folding"):
        carrier = carriers.get(gene, "")
    return _delivery(route, location, key, source, carrier)


def _pair_defaults(root):
    tree = ast.parse((root / "runs/oligomerization.py").read_text(encoding="utf-8"))
    pair = next(node for node in tree.body if isinstance(node, ast.ClassDef) and node.name == "Pair")
    assigns = _assignments(pair)
    return (_rate(assigns["association"].args[0], -1, -1),
            _rate(assigns["dissociation"].args[0], 0, -1))


def _particle_pairings(calls, stock, genes, source, defaults, names):
    """Bind a single unbranched chain-to-particle path of native Pair calls."""
    pairs = defaultdict(list)
    for call in calls.get("runs.oligomerization.Pair", ()):
        unit = _name(_arg(call, 99, "unit"))
        target = _name(_arg(call, 99, "pair"))
        if unit and target:
            pairs[unit].append((target, call))
    if not pairs:
        return []
    losses = defaultdict(list)
    for call in calls.get("runs.protein_turnover.degradation", ()):
        losses[_name(_arg(call, 0, "stock"))].append(_arg(call, 1, "rate"))
    products = {target for targets in pairs.values() for target, _ in targets}
    result = []
    for unit in sorted(pairs.keys() - products):
        location, key = stock(unit)
        candidates = {token.upper() for token in STOCK_TOKEN.findall(key)} & genes
        if not location or len(candidates) != 1:
            continue
        gene, = candidates
        steps = []
        rates = set()
        retires = set()
        size = 1
        cursor = unit
        visited = set()
        line = 0
        try:
            while cursor in pairs:
                if cursor in visited:
                    raise ValueError("cycling Pair path")
                visited.add(cursor)
                (target, call), = pairs[cursor]
                if stock(target)[0] != location or len(losses[cursor]) != 1:
                    raise ValueError("uncertain Pair compartment or precursor loss")
                association = _arg(call, 99, "association")
                dissociation = _arg(call, 99, "dissociation")
                rates.add((_rate(association, -1, -1, names) if association else defaults[0],
                           _rate(dissociation, 0, -1, names) if dissociation else defaults[1]))
                retires.add(_rate(losses[cursor][0], 0, -1, names))
                steps.append((size, size, size * 2))
                size *= 2
                cursor = target
                line = line or call.lineno
            (association, dissociation), = rates
            loss, = retires
        except (ValueError, ZeroDivisionError):
            continue
        result.append((gene, Homomer(
            location, stock(cursor)[1], tuple(steps), True,
            association, dissociation, 0.0, loss, f"{source}:{line}",
        )))
    return result


def _translated_deliveries(calls, stock, genes, source, names):
    """Read literal waits from linear translated_product–Delivery chains."""
    moves = defaultdict(list)
    for call in calls.get("runs.expression_sources.Delivery", ()):
        start = _name(_arg(call, 99, "incoming"))
        target = _name(_arg(call, 99, "ready"))
        if start and target:
            moves[start].append((target, call))
    result = []
    for birth in calls.get("runs.processing_clients.translated_product", ()):
        prefix = _literal(_arg(birth, 0, "key"), "")
        cursor = _name(_arg(birth, 4, "product"))
        if not isinstance(prefix, str):
            continue
        candidates = [g for g in genes if prefix.startswith(g.lower().replace("-", "_") + "_")]
        if not candidates:
            continue
        gene = min(candidates, key=lambda candidate: (-len(candidate), candidate))
        if cursor not in moves:
            location, product = stock(cursor)
            if location and product.startswith(("active_", "free_", "mature_", "ready_")):
                result.append((gene, _delivery("direct", location, product, f"{source}:{birth.lineno}")))
            continue
        kinds = []
        rates = []
        visited = set()
        try:
            while cursor in moves:
                if cursor in visited:
                    raise ValueError("cycling delivery path")
                visited.add(cursor)
                (target, call), = moves[cursor]
                previous, _ = stock(cursor)
                location, product = stock(target)
                if not location or not previous:
                    raise ValueError("unknown delivery compartment")
                stage = ENTRY.get(location, "entry") if location != previous else (
                    "fold" if location == "cytosol" else "mature"
                )
                speed = _arg(call, 99, "speed")
                kinds.append(stage)
                rates.append(_rate(speed, 0, -1, names) if speed is not None else 1.0)
                cursor = target
        except (ValueError, ZeroDivisionError):
            continue
        result.append((gene, Delivery(
            location, "explicit_waits", product, tuple(kinds), tuple(rates), f"{source}:{birth.lineno}",
        )))
    return result


def _matrix_deliveries(calls, stock, genes, source):
    """Bind a demonstrated matrix cargo route as one assumed HeLa wait."""
    matrix_calls = calls.get("runs.contributions.l03_tfam_import.matrix_delivery", ())
    if not matrix_calls:
        return []
    # A helper can take an already modified or bound chain. Bind only
    # when the source directly credits the cargo with newly made chains.
    arrivals = {
        _name(_arg(call, 0, "stock")) for call in calls.get("runs.protein_turnover.synthesis", ())
    } | {
        _name(_arg(call, 99, "product"))
        for call in calls.get("runs.contributions.translation.Translation", ())
    } | {
        _name(_arg(call, 4, "product")) for call in calls.get("runs.processing_clients.translated_product", ())
    }
    result = []
    for call in matrix_calls:
        gene = _literal(_arg(call, 0, "name"), "")
        cargo = _name(_arg(call, 1, "cargo"))
        location, product = stock(_name(_arg(call, 2, "product")))
        if (
            not isinstance(gene, str) or gene.upper() not in genes
            or cargo not in arrivals or stock(cargo)[0] != "cytosol"
            or location != "mitochondrial_matrix"
        ):
            continue
        result.append((gene.upper(), _delivery(
            "entry", location, product, f"{source}:{call.lineno}", "TOM/TIM23-PAM/MPP/PITRM1",
        )))
    return result


def _scan(root, accessions, origins, indexed_files, matrix_precursors, carriers):
    delivery = defaultdict(list)
    homomers = defaultdict(list)
    notes = defaultdict(set)
    by_accession = defaultdict(list)
    for gene, accession in accessions.items():
        by_accession[accession].append(gene)
    genes_by_accession = {a: genes[0] for a, genes in by_accession.items() if len(genes) == 1}
    gene_names = set(accessions) | set(origins)
    pair_defaults = _pair_defaults(root)
    for path in sorted((root / "runs/contributions").glob("*.py")):
        if path.name.startswith("_"):
            continue
        file = path.relative_to(root).as_posix()
        content = path.read_text(encoding="utf-8")
        tokens = set(TOKEN.findall(content))
        corroborated = {genes_by_accession[acc] for acc in tokens & genes_by_accession.keys()}
        candidates = indexed_files.get(file, set()) | (corroborated & tokens)
        for gene in candidates:
            origins[gene].add(file)
        # An explicit accession can establish a candidate for expression
        # without establishing the reaction's stoichiometry, substrate or
        # destination. Keep these references out of topology inference.
        for acc in set(ACCESSION.findall(content)) & genes_by_accession.keys():
            gene = genes_by_accession[acc]
            if gene not in candidates:
                origins[gene].add(file + "#" + acc)
        tree = ast.parse(content, filename=file)
        imports = _imports(tree)
        names = _assignments(tree)
        declared = _stocks(names)
        # Older SC03 modules often give a human symbol in prose and in
        # the filename or a Stock label, without a database accession.
        # Use this double match ONLY to propose one HeLa expression
        # cohort with an independent, unique protein and RNA identity.
        # It does not identify the active product, its location or law.
        # Require whole tokens in both places to avoid prefix matches.
        labels = set(path.stem.split("_"))
        for _, key in declared.values():
            labels.update(key.split("_"))
        symbols = {label.upper() for label in labels if len(label) >= 3 and label.islower()}
        for gene in (symbols & tokens & accessions.keys()) - candidates:
            origins[gene].add(file + "#symbol")

        def stock(product):
            if product in declared:
                return declared[product]
            if product in imports:
                return _imported_stock(root, imports[product])
            return "", product

        calls = defaultdict(list)
        for call in ast.walk(tree):
            if isinstance(call, ast.Call):
                calls[_callee(call, imports)].append(call)

        for function in sorted(DELIVERY_CALLS | HOMOMER_CALLS | {
            "runs.protein_lifetimes.lifetime", "runs.er_oxidation.oxidation",
        }):
            for call in calls.get(function, ()):
                gene = _literal(_arg(call, int(function.endswith(("replace_supply", "assemble_supply"))), "gene"))
                if not isinstance(gene, str) or gene not in gene_names:
                    continue
                here = f"{file}:{call.lineno}"
                origins[gene].add(here)
                candidates.add(gene)
                if function == "runs.er_oxidation.oxidation":
                    notes[gene].add(f"ER oxidation declaration for the shared PDIA1 route ({here})")
                if function in HOMOMER_CALLS:
                    try:
                        homomers[gene].append(
                            _generic_homomer(
                                call, function, here, accessions.get(gene), declared, names, ast.get_docstring(tree),
                            )
                        )
                    except (ValueError, TypeError, ZeroDivisionError) as exc:
                        notes[gene].add(f"Unresolved homomer ({here}): {exc}")
                if function in DELIVERY_CALLS:
                    try:
                        delivery[gene].append(_delivery_call(
                            call, function, here, gene, stock, matrix_precursors, carriers,
                        ))
                    except (ValueError, TypeError) as exc:
                        notes[gene].add(f"Unresolved delivery ({here}): {exc}")

        for gene, model in _particle_pairings(calls, stock, candidates, file, pair_defaults, names):
            homomers[gene].append(model)
            origins[gene].add(model.source)
        for gene, model in (
            *_translated_deliveries(calls, stock, candidates, file, names),
            *_matrix_deliveries(calls, stock, candidates, file),
        ):
            delivery[gene].append(model)
            origins[gene].add(model.source)
    return delivery, homomers, notes


def _select(candidates, label, notes):
    if not candidates:
        return None
    signatures = {replace(row, source=""): row for row in candidates}
    if len(signatures) > 1:
        sources = ", ".join(sorted({row.source for row in candidates}))
        notes.add(f"Ambiguous {label}: {sources}")
        return None
    return min(candidates, key=lambda row: row.source)


def _source_set(root, relative, name):
    tree = ast.parse((root / relative).read_text(encoding="utf-8"))
    node = _assignments(tree)[name]
    return set(ast.literal_eval(node.args[0]))


def _retained_assignments(root, path):
    """Use bundled assignment references for portable regeneration."""
    genes = defaultdict(set)
    files = defaultdict(set)
    if path.is_file():
        with path.open(newline="", encoding="utf-8") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                for origin in json.loads(row["sources"]):
                    if "@" not in origin:
                        continue
                    relative = Path(origin.split("@", 1)[1])
                    if relative.is_absolute() or ".." in relative.parts or not (root / relative).is_file():
                        continue
                    genes[row["gene"]].add(origin)
                    files[relative.as_posix()].add(row["gene"])
    return genes, files


ENCODE = "data/mrna/encode_hela_s3_gene_tpm.csv.gz"
NAGARAJ = "frozen/transcripts/stocks.csv.gz"
DECAY = "rna_decay/forecast.csv.gz"
# The frozen Nagaraj reference groups both actins, and lacks unambiguous
# rows for several other cohorts. Read HeLa-S3 ENCODE by stable gene ID.
EXACT_ENSEMBL = {
    # Two overlapping V29 TBCE entries have CCDS1605.1 transcripts.
    # Use just the locus containing ENST00000406207.5 for the Q15813
    # template estimate. No additional templates for ENSG00000285053.
    "TBCE": ("ENSG00000284770", "UCSC GENCODE V29 ENST00000406207.5 CCDS1605.1"),
    "ACTB": ("ENSG00000075624", "https://www.ncbi.nlm.nih.gov/gene/60"),
    "ACTG1": ("ENSG00000184009", "https://www.bgee.org/gene/ENSG00000184009"),
    "VARS1": ("ENSG00000204394", "https://www.bgee.org/gene/ENSG00000204394"),
    "CREBBP": ("ENSG00000005339", "https://www.ncbi.nlm.nih.gov/gene/1387"),
    "EP300": ("ENSG00000100393", "https://www.ncbi.nlm.nih.gov/gene/2033"),
    "BRD4": ("ENSG00000141867", "https://www.ncbi.nlm.nih.gov/gene/23476"),
    "EPOP": ("ENSG00000273604", "https://www.reactome.org/content/detail/R-HSA-9965982"),
    "PPP1CA": ("ENSG00000172531", "https://www.uniprot.org/uniprotkb/P62136/entry"),
    "PPP1CB": ("ENSG00000213639", "https://www.uniprot.org/uniprotkb/P62140/entry"),
    "PPP1CC": ("ENSG00000186298", "https://www.uniprot.org/uniprotkb/P36873/entry"),
    "EEF1A1": ("ENSG00000156508", "https://www.uniprot.org/uniprotkb/P68104/entry"),
    "EEF1G": ("ENSG00000254772", "https://www.uniprot.org/uniprotkb/P26641/entry"),
    "EIF2S3": ("ENSG00000130741", "https://www.uniprot.org/uniprotkb/P41091/entry"),
    "EIF3C": ("ENSG00000184110", "https://www.uniprot.org/uniprotkb/Q99613/entry"),
    "PSMB3": ("ENSG00000277791", "https://www.uniprot.org/uniprotkb/P49720/entry"),
    "TIMM23": ("ENSG00000265354", "https://portal.gdc.cancer.gov/genes/ENSG00000265354"),
    "NCL": ("ENSG00000115053", "https://www.ncbi.nlm.nih.gov/gene/4691"),
}


def _encode_fallbacks(calibration, hepatocytes):
    # Use the HPA table only for an exact stable-ID crosswalk. Whole-cell
    # poly(A) HeLa-S3 RNA-seq provides both TPM observations (ENCSR000CPR,
    # two biological replicates). Scale their mean by the shared HeLa
    # template budget. The cell-type and poly(A) transfers are assumptions.
    identities = {
        gene: (ensembl, f"runs/expression_hepatocytes.py#HEPATOCYTE_RNA[{gene}]")
        for gene, (ensembl, _) in hepatocytes.items()
        if isinstance(ensembl, str) and re.fullmatch(r"ENSG\d{11}", ensembl)
    }
    identities.update(EXACT_ENSEMBL)
    # Version these joins with the same GENCODE V29 used by the
    # experiment. Keep stable-ID crosswalks above for renamed loci.
    # gencode.py documents and regenerates this narrow symbol table.
    path = calibration.parents[1] / "runs/hela/encode_names.tsv"
    with path.open(encoding="utf-8", newline="") as raw:
        for item in csv.DictReader(raw, delimiter="\t"):
            key, stable = item["gene"], item["gene_id"].split(".")[0]
            if key in identities and identities[key][0] != stable:
                continue
            identities[key] = (stable, f"runs/hela/encode_names.tsv#{key}")
    owners = defaultdict(set)
    for gene, (ensembl, _) in identities.items():
        owners[ensembl].add(gene)
    encode = defaultdict(list)
    for version, rows in _groups(calibration, ENCODE, "gene_id").items():
        encode[version.partition(".")[0]].extend(rows)
    frozen = calibration / "frozen"
    decay = _groups(frozen, DECAY, "gene_symbol")
    settings = json.loads((frozen / "transcripts/settings.json").read_text(encoding="utf-8"))
    fallback_loss = max(0.0, settings["median_fallback_h_inv"] - settings["source_growth_h_inv"])
    result = {}
    for gene, (ensembl, identity) in identities.items():
        if len(owners[ensembl]) != 1 or len(encode[ensembl]) != 1:
            continue
        row = encode[ensembl][0]
        first, second = float(row["tpm_rep1"]), float(row["tpm_rep2"])
        if not (math.isfinite(first) and math.isfinite(second) and min(first, second) > 0):
            continue
        observed = decay.get(gene, ())
        if len(observed) == 1:
            loss = float(observed[0]["predicted_intrinsic_h_inv"])
            status = "capped_24h" if observed[0]["capped"] == "1" else "measured_apparent"
            loss_source = f"calibration/hela/frozen/{DECAY}#{gene}"
        else:
            loss = fallback_loss
            status = "median_fallback"
            loss_source = "calibration/hela/frozen/transcripts/settings.json#median_fallback_h_inv"
        result[gene] = (RNAFallback(
            (first + second) / 2e6, loss, f"calibration/hela/{ENCODE}#{row['gene_id']}",
            identity, loss_source,
        ), status)
    return result


def generate(root: Path, *, installed: Path | None = None, output: Path = TABLE):
    """Write a deterministic local projection from sources and frozen inputs."""
    calibration = root / "calibration/hela"
    frozen = calibration / "frozen"
    abundance = _groups(frozen, "abundance/copies.csv.gz", "accession")
    turnover = _groups(frozen, "turnover/maintenance.csv.gz", "gene")
    rna = _groups(frozen, "transcripts/stocks.csv.gz", "gene_symbol")
    priors = _groups(frozen, "template_estimate/features.csv.gz", "gene_symbol")
    named = _named_cohorts(root)
    aliases = {accession: gene for gene, accession in named.items()}
    candidate_ids = {
        gene: rows[0]["accession"] for gene, rows in turnover.items()
        if len(rows) == 1 and len(abundance.get(rows[0]["accession"], ())) == 1
    }
    accessions = {**candidate_ids, **named}
    if installed is None:
        origins, files = _retained_assignments(root, root / "runs/hela/promoted.tsv")
    else:
        origins, files = _installed(root, installed)

    profiles = (
        ("runs/transcript_parameters.py", "LOCI", None),
        ("runs/hela/nuclear_rna.py", "EXTRA_LOCI", None),
        ("runs/expression_hepatocytes.py", "HEPATOCYTE_RNA", None),
        ("runs/elongation_parameters.py", "PARAMETERS", 2),
        ("runs/protein_lifetime_data.py", "PROFILES", 1),
    )
    loci = {}
    hepatocytes = {}
    for relative, table, accession_column in profiles:
        line, records = _source_table(root, relative, table)
        if table == "HEPATOCYTE_RNA":
            hepatocytes = records
        for gene, row in records.items():
            if accession_column is not None and gene in accessions and row[accession_column] != accessions[gene]:
                continue
            declaration = f"{relative}:{line}#{table}[{gene}]"
            origins[gene].add(declaration)
            if table in ("LOCI", "EXTRA_LOCI"):
                loci[gene] = f"{row[0]}@{declaration}"
    baseline_names = _dict_arguments(root, "runs/hela/context.py", "ID")
    for gene in named:
        origins[gene].add("runs/hela/context.py#ID" if gene in baseline_names
                          else "runs/hela/metabolism.py#EXTENDED")
    # The earlier DUS2 experiment exposes a VARS1 client without a
    # transcript declaration. Its frozen Nagaraj group also contains
    # six other entries. Join its separate ENCODE measurements by ID.
    origins["VARS1"].add("runs/contributions/l05_dus2.py#VARS1")
    origins["EIF3C"].add("runs/contributions/l06_eif3c.py#EIF3C")
    origins["NCL"].add("runs/contributions/l05_nucleolin.py#NCL")
    origins["TUBGCP5"].add("runs/contributions/l01_tubgcp5.py#Q96RT8")
    origins["TUBA4A"].add("runs/contributions/l01_tuba4a.py#P68366")
    for gene in ("PPP1CA", "PPP1CB", "PPP1CC"):
        origins[gene].add("runs/hela/stress_translation.py#GENES")

    source_file = "runs/expression_sources.py"
    precursors = _source_set(root, source_file, "MATRIX_PRESEQUENCES")
    _, carriers = _source_table(root, source_file, "NUCLEAR_CARRIERS")
    delivery, homomers, notes = _scan(root, accessions, origins, files, precursors, carriers)
    rna_fallbacks = _encode_fallbacks(calibration, hepatocytes)
    rows = []
    for gene, origins_for_gene in sorted(origins.items()):
        accession = accessions.get(gene, "")
        transcripts = rna.get(gene, ())
        retirement = next(
            (row for row in turnover.get(gene, ()) if row["accession"] == accession), {},
        )
        baseline_rna = len(transcripts) == 1 and float(transcripts[0]["fraction"]) > 0
        fallback, rna_status = (None, transcripts[0]["decay_status"]) if baseline_rna else (
            rna_fallbacks.get(gene, (None, ""))
        )
        if gene in named:
            status, reason = "named", "Existing HeLa expression cohort"
        elif gene == "NDUFA4" and accession == "O00483":
            # The same accession is already assigned its renamed RNA.
            status, reason = "excluded", "O00483 expressed as COXFA4 by respiratory.py"
        elif gene == "SKIV2L" and accession == "Q15477":
            status, reason = "excluded", "Q15477 expressed as SKIC2 by exosome.py"
        elif accession in aliases:
            status, reason = "excluded", f"Accession already named as {aliases[accession]}"
        elif RIBOSOMAL.fullmatch(gene) or gene.startswith("MT-"):
            status, reason = "excluded", "Dedicated ribosomal or mitochondrial-genome group"
        elif not accession:
            status, reason = "blocked", "Missing or ambiguous frozen HeLa protein accession"
        elif not baseline_rna and fallback is None:
            status, reason = "blocked", "Missing or ambiguous positive frozen HeLa RNA stock"
        else:
            status, reason = "extra", ""
        evidence = notes[gene]
        route = _select(delivery[gene], "delivery", evidence)
        assembly = _select(homomers[gene], "homomer", evidence)
        if route is None and not any("delivery" in item for item in evidence):
            evidence.add("Delivery unresolved by a single inventoried chain route")
        rows.append(Promotion(
            gene, accession, status, reason, tuple(sorted(origins_for_gene)), loci.get(gene, ""),
            retirement.get("source_status", ""), rna_status, len(priors.get(gene, ())) == 1,
            route, assembly, tuple(sorted(evidence)), fallback,
        ))
    fields = tuple(Promotion.__dataclass_fields__)
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            values = asdict(row)
            for key in ("sources", "delivery", "homomer", "notes", "rna_fallback"):
                values[key] = json.dumps(values[key], separators=(",", ":"))
            values["template_prior"] = int(row.template_prior)
            writer.writerow(values)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--installed", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.root / "runs/hela/promoted.tsv"
    rows = generate(args.root, installed=args.installed, output=output)
    named = sum(row.status == "named" for row in rows)
    extra = sum(row.status == "extra" for row in rows)
    included = [row for row in rows if row.status in ("extra", "named")]
    delivery = sum(row.delivery is not None for row in included)
    homomers = sum(row.homomer is not None for row in included)
    print(f"{output}: {extra} extra, {named} named, {delivery} delivery routes, "
          f"{homomers} homomers, {len(rows) - extra - named} unavailable or reserved")


if __name__ == "__main__":
    main()
