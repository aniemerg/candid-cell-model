"""Inventory Boundless Complex Portal donors from source, without importing them.

Portal identities and membership come from the donor's leading docstring.
Topology and rate expressions come from its AST and retain donor U/T units.
The compartment is a local stock index. A donor may index membrane or
secretory species by cytosol for bookkeeping, so leading location notes
are retained. Imported stocks retain their qualified registry references.
The inventory does not assign a HeLa copy number or kinetic calibration.
"""

import ast
import csv
from dataclasses import asdict, dataclass, fields
from functools import cache
import gzip
import json
from pathlib import Path
import re
from typing import NamedTuple


ROOT = Path(__file__).resolve().parents[2]
TABLE = Path(__file__).with_name("complex_rosters.tsv")
HEADER = re.compile(r"^Human Complex Portal (CPX-\d+), complex-9606\.tsv line (\d+)\. (.+)$", re.S)
ACCESSION = r"(?:[OPQ]\d[A-Z0-9]{3}\d|[A-NR-Z]\d(?:[A-Z][A-Z0-9]{2}\d){1,2})(?:-\d+|-PRO_\d+)?"
PROTEIN = re.compile(rf"([A-Z0-9][A-Z0-9.-]*) ({ACCESSION}) x([1-9]\d*)")
CHEMICAL = re.compile(r"(.+?) (CHEBI:\d+) x([1-9]\d*)(?: (.*))?")
PMID_LIST = re.compile(r"\bPMIDs?\s+(\d+(?:,\s*\d+)*)")
LOCATION = re.compile(r"cytosol|nucle(?:ar|us)|mitochondri|matrix|Golgi|membrane|peroxisom|lysosom|"
                      r"endoplasm|\bER\b|extracellular|centrosom|cortic", re.I)


class Member(NamedTuple):
    gene: str
    accession: str
    copies: int


class Chemical(NamedTuple):
    name: str
    accession: str
    copies: int
    note: str


class StockBinding(NamedTuple):
    role: str
    expression: str
    registry: str
    compartment: str
    stock_name: str


class Effect(NamedTuple):
    operation: str
    amount: str
    roles: tuple[str, ...]


@dataclass(frozen=True)
class Reaction:
    name: str
    rate: str
    effects: tuple[Effect, ...]


@dataclass(frozen=True)
class Binding:
    component: str
    label: str
    line: int
    stocks: tuple[StockBinding, ...]
    parameters: tuple[tuple[str, str], ...]
    arguments: tuple[tuple[str, str], ...]
    reactions: tuple[Reaction, ...]
    assembly_products: tuple[str, ...]
    source: str


@dataclass(frozen=True)
class Roster:
    cpx: str
    name: str
    portal_row: int | None
    members: tuple[Member, ...]
    chemicals: tuple[Chemical, ...]
    compartment: str
    compartment_basis: str
    location_notes: tuple[str, ...]
    bindings: tuple[Binding, ...]
    pmids: tuple[str, ...]
    evidence: tuple[str, ...]
    source: str
    source_doc: str
    status: str
    reasons: tuple[str, ...]

    def matches(self, cohorts):
        """Check every declared member against a gene to accession mapping."""
        return bool(self.members) and all(cohorts.get(member.gene) == member.accession for member in self.members)


@cache
def expressed():
    """Exact maintenance and transcript matches for physical CPX assemblies."""
    from . import promotion
    root = Path(__file__).resolve().parents[2] / "calibration" / "hela" / "frozen"
    with gzip.open(root / "transcripts" / "stocks.csv.gz", "rt", newline="", encoding="utf-8") as stream:
        expressed = {row["gene_symbol"] for row in csv.DictReader(stream)
                     if float(row["fraction"] or 0) > 0
                     and re.fullmatch(r"ENSG\d+(?:\.\d+)?", row["source_ensembl_ids"])}
    with gzip.open(root / "turnover" / "maintenance.csv.gz", "rt", newline="", encoding="utf-8") as stream:
        accessions = {}
        for row in csv.DictReader(stream):
            if row["gene"] in expressed and float(row["input_copies"] or 0) > 0:
                accessions.setdefault(row["gene"], set()).add(row["accession"])
    matched = {gene: next(iter(ids)) for gene, ids in accessions.items() if len(ids) == 1}
    # Include the same exact HeLa-S3 templates as the expression program.
    for gene, row in promotion.bindings().items():
        if row.status in ("extra", "named") and row.rna_fallback is not None:
            if matched.setdefault(gene, row.accession) != row.accession:
                raise ValueError(f"Incompatible complex identity for {gene}")
    return matched


def _assignments(body):
    result = {}
    for statement in body:
        if isinstance(statement, ast.Assign) and len(statement.targets) == 1:
            target = statement.targets[0]
        elif isinstance(statement, ast.AnnAssign):
            target = statement.target
        else:
            continue
        if isinstance(target, ast.Name) and statement.value is not None:
            result[target.id] = statement.value
    return result


def _qualified(node):
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        return f"{_qualified(node.value)}.{node.attr}"
    return ""


def _callee(call):
    return _qualified(call.func) if isinstance(call, ast.Call) else ""


def _keywords(call):
    return {kw.arg: kw.value for kw in call.keywords if kw.arg}


def _value(node):
    return node.value if isinstance(node, ast.Constant) and isinstance(node.value, str) else ""


def _shown(node):
    return ast.unparse(node) if node is not None else ""


def _imports(body):
    names = {}
    for node in body:
        if isinstance(node, ast.ImportFrom) and node.module:
            for name in node.names:
                names[name.asname or name.name] = f"{node.module}.{name.name}"
        elif isinstance(node, ast.Import):
            for name in node.names:
                key = name.asname or name.name.split(".", 1)[0]
                names[key] = name.name if name.asname else key
    return names


def _stock(role, node, assigned, imports):
    expression = _shown(node)
    seen = set()
    while isinstance(node, ast.Name) and node.id in assigned and node.id not in seen:
        seen.add(node.id)
        node = assigned[node.id]
    if _callee(node) == "cell.stock" and len(node.args) >= 2:
        compartment, stock_name = node.args[:2]
        return StockBinding(role, expression, _shown(node), _shown(compartment), _value(stock_name))
    registry = _shown(node)
    root = re.match(r"[A-Za-z_]\w*", registry)
    if root and root[0] in imports:
        registry = imports[root[0]] + registry[root.end():]
    return StockBinding(role, expression, registry, "", "")


def _reaction(name, call):
    args = _keywords(call)
    effects = args.get("per_cycle")
    topology = []
    if isinstance(effects, (ast.List, ast.Tuple)):
        for term in effects.elts:
            op = _callee(term)
            if op in ("spend", "form", "move") and len(term.args) == (3 if op == "move" else 2):
                topology.append(Effect(op, _shown(term.args[0]), tuple(map(_shown, term.args[1:]))))
            else:
                topology.append(Effect("raw", _shown(term), ()))
    elif effects is not None:
        topology.append(Effect("raw", _shown(effects), ()))
    return Reaction(name, _shown(args.get("rate")), tuple(topology))


def _assembly_products(reactions):
    """Find intact products of reversible two-input joins in one component."""
    products = []
    for forward in reactions:
        if not all(effect.operation in ("spend", "form") and effect.amount.isdecimal()
                   and int(effect.amount) > 0 for effect in forward.effects):
            continue
        consumed = [term for term in forward.effects if term.operation == "spend"]
        output = [term for term in forward.effects if term.operation == "form"]
        if sum(int(term.amount) for term in consumed) < 2 or len(output) != 1 or output[0].amount != "1":
            continue
        reversed_effects = sorted(Effect("form" if t.operation == "spend" else "spend", t.amount, t.roles)
                                  for t in forward.effects)
        if any(sorted(other.effects) == reversed_effects for other in reactions):
            products.append(output[0].roles[0])
    return tuple(dict.fromkeys(products))


def _bindings(tree):
    assigned = _assignments(tree.body)
    names = _imports(tree.body)
    classes = {node.name: _assignments(node.body) for node in tree.body if isinstance(node, ast.ClassDef)}
    aliases = {id(node): key for key, node in assigned.items()}
    scope = [node for statement in tree.body if not isinstance(statement, (ast.ClassDef, ast.FunctionDef))
             for node in ast.walk(statement) if isinstance(node, ast.Call)]
    labels = {id(call.func.value): _value(call.args[0]) for call in scope
              if isinstance(call.func, ast.Attribute) and call.func.attr == "named" and call.args}
    bindings = []
    for call in sorted(scope, key=lambda node: (node.lineno, node.col_offset)):
        component = _callee(call)
        if component not in classes:
            continue
        declared = classes[component]
        args = _keywords(call)
        stocks = tuple(_stock(role, value, assigned, names) for role, value in args.items()
                       if _callee(declared.get(role)) == "reads_amount")
        param = tuple((name, _shown(value.args[0])) for name, value in declared.items()
                      if _callee(value) == "parameter" and value.args)
        reactions = tuple(_reaction(name, value) for name, value in declared.items() if _callee(value) == "cycle")
        products = _assembly_products(reactions)
        bindings.append(Binding(component, labels.get(id(call), aliases.get(id(call), "")), call.lineno, stocks, param,
                                tuple((name, _shown(arg)) for name, arg in args.items()), reactions, products,
                                _value(declared.get("source"))))
    return tuple(bindings)


def _portal(doc):
    header = HEADER.fullmatch(doc)
    if header is None:
        return "", None, "", (), (), (), ("Missing or malformed Complex Portal header",)
    cpx, row, description = header.groups()
    roster, separator, evidence = description.partition(". ECO:")
    name, split, components = roster.rpartition(". ")
    if not separator or not split:
        return cpx, int(row), "", (), (), (), ("Missing roster or evidence delimiter",)
    members, chemicals, reasons = [], [], []
    for item in components.split(", "):
        protein = PROTEIN.fullmatch(item)
        chemical = CHEMICAL.fullmatch(item)
        if protein:
            gene, accession, count = protein.groups()
            members.append(Member(gene, accession, int(count)))
        elif chemical:
            ligand, accession, count, note = chemical.groups()
            chemicals.append(Chemical(ligand, accession, int(count), note or ""))
        else:
            reasons.append(f"Unresolved participant: {item}")
    if len({m.gene for m in members}) != len(members) or len({m.accession for m in members}) != len(members):
        reasons.append("Participant identity repeated in the declared roster")
    return cpx, int(row), name, tuple(members), tuple(chemicals), tuple(re.findall(r"ECO:\d+", "ECO:" + evidence)), tuple(reasons)


def _extract(path, root):
    source = path.relative_to(root).as_posix()
    cpx = f"CPX-{path.stem.removeprefix('bl_cpx_')}"
    text = path.read_text(encoding="utf-8")
    try:
        tree = ast.parse(text, filename=source)
    except SyntaxError as error:
        return Roster(cpx=cpx, name="", portal_row=None, members=(), chemicals=(), compartment="",
                      compartment_basis="", location_notes=(), bindings=(), pmids=(), evidence=(),
                      source=source, source_doc="", status="unsupported", reasons=(str(error),))
    doc = ast.get_docstring(tree) or ""
    declared, row, name, members, chemicals, evidence, portal_reasons = _portal(doc)
    reasons = list(portal_reasons)
    if declared and declared != cpx:
        reasons.append(f"Filename accession {cpx} differs from declared {declared}")
    bindings = _bindings(tree)
    assembly = [binding for binding in bindings if binding.assembly_products]
    compartments = {stock.compartment for binding in assembly for stock in binding.stocks
                    if stock.role in binding.assembly_products and stock.compartment}
    compartment = next(iter(compartments)) if len(compartments) == 1 else ""
    if not assembly:
        reasons.append("No local reversible assembly topology resolved from component cycles")
    elif len(compartments) != 1:
        reasons.append("No unique stock index among the local assembly products")
    if chemicals:
        reasons.append("Cargo chemistry includes explicit nonprotein participants")
    if any("-" in member.accession for member in members):
        reasons.append("Roster specifies an isoform or processed chain accession")
    head = text.splitlines()[:next((node.lineno - 1 for node in tree.body
                                   if isinstance(node, (ast.Import, ast.ImportFrom))), 0)]
    notes = tuple(line.removeprefix("#").strip() for line in head if line.startswith("#") and LOCATION.search(line))
    pmids = tuple(dict.fromkeys(pmid for group in PMID_LIST.findall(doc) for pmid in re.findall(r"\d+", group)))
    return Roster(cpx, name, row, members, chemicals, compartment, "donor_stock_index" if compartment else "",
                  notes, bindings, pmids, evidence, source, doc,
                  ("unsupported" if not members or not assembly else "qualified" if reasons else "resolved"), tuple(reasons))


def extract(root=None):
    """Return one source-derived row per bl_cpx donor, in portable order."""
    root = Path(root) if root is not None else ROOT
    paths = sorted((root / "runs" / "contributions").glob("bl_cpx_*.py"))
    if not paths:
        raise ValueError(f"No Complex Portal donor files found under {root}")
    return tuple(_extract(path, root) for path in paths)


STRUCTURED = ("members", "chemicals", "location_notes", "bindings", "pmids", "evidence", "reasons")


def generate(output=TABLE, *, root=None):
    """Write deterministic TSV rows and return their typed source records."""
    result = extract(root)
    with Path(output).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=[field.name for field in fields(Roster)],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for roster in result:
            row = asdict(roster)
            for key in STRUCTURED:
                row[key] = json.dumps(row[key], ensure_ascii=False, separators=(",", ":"))
            writer.writerow(row)
    return result


def _decode_binding(row):
    for key in ("parameters", "arguments"):
        row[key] = tuple(tuple(item) for item in row[key])
    row["stocks"] = tuple(StockBinding(*item) for item in row["stocks"])
    row["assembly_products"] = tuple(row["assembly_products"])
    row["reactions"] = tuple(Reaction(r["name"], r["rate"], tuple(Effect(op, amount, tuple(roles))
                                                               for op, amount, roles in r["effects"]))
                             for r in row["reactions"])
    return Binding(**row)


@cache
def rosters(path=TABLE):
    """Read a generated TSV without consulting any donor source files."""
    result = []
    with Path(path).open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            row["portal_row"] = int(row["portal_row"]) if row["portal_row"] else None
            for key in STRUCTURED:
                row[key] = tuple(json.loads(row[key]))
            row["members"] = tuple(Member(*item) for item in row["members"])
            row["chemicals"] = tuple(Chemical(*item) for item in row["chemicals"])
            row["bindings"] = tuple(_decode_binding(item) for item in row["bindings"])
            result.append(Roster(**row))
    return tuple(result)
