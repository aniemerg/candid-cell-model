"""Static registry of reversible binary contacts using partner_binding.

The pair occupies one equivalent of each donor stock. It describes a
modeled encounter, with no inference of native complex stoichiometry or
cargo throughput. Participant identities come from explicit donor UniProt
annotations. Kinetics and residence retain donor U/T units. Terminal-form
branches remain separate rows of one group, for downstream owners to map
to their actual chain forms.
"""

import ast
import csv
from dataclasses import asdict, dataclass, fields, replace
from functools import cache
import json
import math
from pathlib import Path
import re

from . import complex_rosters as cpx


ROOT = cpx.ROOT
TABLE = Path(__file__).with_name("partner_rosters.tsv")
HELPER = "runs.partner_binding"
ANNOTATION = re.compile(r"\bUniProtKB \d{4}_\d{2} (.+)")
PROTEIN = re.compile(rf"\b([A-Z0-9][A-Z0-9.-]*) ({cpx.ACCESSION})(?![\w-])")
RESPONSE = re.compile(r"\b[A-Z][A-Za-z0-9_]+\.[a-z_][a-z_0-9]*\b")
URL = re.compile(r"https?://[^\s),]+")


@dataclass(frozen=True)
class Roster:
    response_id: str
    group: str
    kind: str
    members: tuple[cpx.Member, ...]
    compartment: str
    form: str
    incoming: str
    existing: str
    occupied: str
    association: str
    release: str
    scale: str
    association_per_u_t: float | None
    release_per_t: float | None
    scale_u: float | None
    residence_t: float | None
    resident: bool | None
    effect_targets: tuple[str, ...]
    pmids: tuple[str, ...]
    urls: tuple[str, ...]
    evidence: tuple[str, ...]
    source: str
    line: int | None
    source_doc: str
    status: str
    reasons: tuple[str, ...]

    def matches(self, cohorts):
        """Check exact accession matches for both declared proteins."""
        return len(self.members) == 2 and all(cohorts.get(m.gene) == m.accession for m in self.members)


def _positive(node):
    if isinstance(node, ast.Constant) and type(node.value) in (int, float):
        number = float(node.value)
        if math.isfinite(number) and number > 0.0:
            return number
    return None


def _units(node, op, unit):
    if isinstance(node, ast.BinOp) and isinstance(node.op, op) and ast.unparse(node.right) == unit:
        return _positive(node.left)
    return None


def _boolean(node):
    return node.value if isinstance(node, ast.Constant) and type(node.value) is bool else None


def _helper(root):
    path = root / "runs" / "partner_binding.py"
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=path.name)
    contact = next(node for node in tree.body if isinstance(node, ast.ClassDef) and node.name == "Contact")
    declared = cpx._assignments(contact.body)
    defaults = {key: value.args[0] for key, value in declared.items()
                if cpx._callee(value) == "parameter" and value.args}
    cycles = tuple(cpx._reaction(key, value) for key, value in declared.items() if cpx._callee(value) == "cycle")
    topology = (("spend", "1", ("incoming",)), ("spend", "1", ("existing",)), ("form", "1", ("occupied",)))
    supported = (len(cycles) == 2 and cpx._assembly_products(cycles) == ("occupied",)
                 and any(set(c.effects) == set(topology) for c in cycles))
    return defaults, supported


def _calls(tree, imports):
    calls = []
    labels = {}
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr == "named" and node.args:
            labels[id(node.func.value)] = cpx._value(node.args[0])
        callee = cpx._callee(node)
        head, dot, tail = callee.partition(".")
        registry = imports.get(head, head) + dot + tail
        if registry in (f"{HELPER}.partner", f"{HELPER}.Contact"):
            calls.append((node, registry.rpartition(".")[2]))
    calls.sort(key=lambda item: (item[0].lineno, item[0].col_offset))
    return calls, labels


def _metadata(text):
    comments = tuple(line.lstrip()[1:].strip() for line in text.splitlines() if line.lstrip().startswith("#"))
    annotations = tuple(match[1] for line in comments if (match := ANNOTATION.search(line)))
    identities = tuple(dict.fromkeys(PROTEIN.findall(" ".join(annotations))))
    context = " ".join(comments)
    pmids = tuple(dict.fromkeys(pmid for group in cpx.PMID_LIST.findall(context) for pmid in re.findall(r"\d+", group)))
    evidence = tuple(line for line in comments if re.search(r"UniProt|HI-union|HuRI|IntAct|PMID|doi:", line))
    return identities, tuple(dict.fromkeys(RESPONSE.findall(context))), pmids, tuple(dict.fromkeys(URL.findall(context))), evidence


def _member(gene, identities):
    accession = {a for g, a in identities if g == gene}
    return cpx.Member(gene, next(iter(accession)), 1) if len(accession) == 1 else None


def _row(call, kind, *, identities, path, assigned, imports, labels, defaults, topology, shared):
    args = cpx._keywords(call)
    reasons = []
    compartment = incoming = occupied = form = ""
    resident = None
    if kind == "partner":
        def arg(index, name):
            return call.args[index] if len(call.args) > index else args.get(name)

        genes = cpx._value(arg(0, "gene")), cpx._value(arg(1, "peer"))
        peer = arg(2, "existing")
        nuclear = _boolean(args.get("nuclear"))
        if nuclear is not None:
            compartment = "nucleus" if nuclear else "cytosol"
        resident = _boolean(args.get("resident"))
        response = f"partner_{genes[0].lower()}_contact" if genes[0] else ""
        if genes[0] and genes[1]:
            incoming = f"partner_{genes[0].lower()}_free"
            occupied = f"partner_{genes[0].lower()}_with_{genes[1].lower()}"
        role = "translated_partner"
    else:
        genes = tuple(gene for gene, _ in identities) if len(identities) == 2 else ()
        peer = args.get("existing")
        response = labels.get(id(call), "")
        incoming = cpx._stock("incoming", args.get("incoming"), assigned, imports).registry
        bound = cpx._stock("occupied", args.get("occupied"), assigned, imports)
        occupied = bound.stock_name or bound.registry
        compartment = bound.compartment
        form = next((label for label in ("plain", "acetyl", "processed")
                     if label in response.split("_") or label in incoming.split(".")), "")
        role = "preexisting_contact"
    existing = cpx._stock("existing", peer, assigned, imports).registry
    members = tuple(member for gene in genes if (member := _member(gene, identities)) is not None)
    if len(members) != 2 or len({m.gene for m in members}) != 2 or len({m.accession for m in members}) != 2:
        reasons.append("No unique annotated gene and accession for each distinct partner")
    if not existing:
        reasons.append("Missing partner stock in the existing registry")
    if compartment not in ("cytosol", "nucleus"):
        reasons.append("No literal soluble donor compartment")
    if not topology:
        reasons.append("Unsupported helper stoichiometry or nonreversible contact")
    if not response:
        reasons.append("No exact donor contact response identifier")

    on = args.get("association", defaults.get("association") if kind == "Contact" else None)
    off = args.get("release", defaults.get("release") if kind == "Contact" else None)
    scale = args.get("scale", defaults.get("scale") if kind == "Contact" else None)
    on_value = _units(on, ast.Div, "U * T")
    off_value = _units(off, ast.Div, "T")
    scale_value = _units(scale, ast.Mult, "U")
    if on_value is None or off_value is None or (scale is not None and scale_value is None):
        reasons.append("Nonliteral positive donor binding or release scale")
    status = "unsupported" if reasons else "resolved"
    if role == "preexisting_contact" and (form or shared > 1):
        reasons.append("Shared precursor has separate terminal-form enrollments")
        if status == "resolved":
            status = "qualified"
    return dict(response_id=response or f"{path.stem}:{call.lineno}", group=path.stem, kind=role, members=members,
                compartment=compartment, form=form, incoming=incoming, existing=existing, occupied=occupied,
                association=cpx._shown(on), release=cpx._shown(off), scale=cpx._shown(scale),
                association_per_u_t=on_value, release_per_t=off_value, scale_u=scale_value,
                residence_t=1.0 / off_value if off_value else None, resident=resident,
                line=call.lineno, status=status, reasons=tuple(reasons))


def _unsupported(path, source, doc, reason, metadata):
    _, effects, pmids, urls, evidence = metadata
    return Roster(response_id=path.stem, group=path.stem, kind="unresolved", members=(), compartment="", form="",
                  incoming="", existing="", occupied="", association="", release="", scale="",
                  association_per_u_t=None, release_per_t=None, scale_u=None, residence_t=None, resident=None,
                  effect_targets=effects, pmids=pmids, urls=urls, evidence=evidence, source=source, line=None,
                  source_doc=doc, status="unsupported", reasons=(reason,))


def _extract(path, text, root, defaults, topology):
    source = path.relative_to(root).as_posix()
    metadata = _metadata(text)
    try:
        tree = ast.parse(text, filename=source)
    except SyntaxError as error:
        return (_unsupported(path, source, "", f"Cannot parse donor source: {error}", metadata),)
    doc = ast.get_docstring(tree) or ""
    imports = cpx._imports(tree.body)
    calls, labels = _calls(tree, imports)
    if not calls:
        return (_unsupported(path, source, doc, "No direct partner_binding contact call", metadata),)
    identities, effects, pmids, urls, evidence = metadata
    assigned = cpx._assignments(tree.body)
    forms = sum(kind == "Contact" for _, kind in calls)
    return tuple(Roster(**_row(call, kind, identities=identities, path=path, assigned=assigned, imports=imports,
                               labels=labels, defaults=defaults, topology=topology, shared=forms),
                        effect_targets=effects, pmids=pmids, urls=urls, evidence=evidence, source=source, source_doc=doc)
                 for call, kind in calls)


def extract(root=None):
    """Read named partner/contact files and all direct shared-helper callers."""
    root = ROOT if root is None else Path(root)
    directory = root / "runs" / "contributions"
    paths = sorted(directory.glob("*.py"))
    if not paths:
        raise ValueError(f"No donor source files found under {directory}")
    defaults, topology = _helper(root)
    result = []
    for path in paths:
        text = path.read_text(encoding="utf-8")
        if path.stem.startswith(("partner_", "contact_")) or "partner_binding" in text:
            result.extend(_extract(path, text, root, defaults, topology))
    ids = [row.response_id for row in result]
    repeated = {label for label in ids if ids.count(label) > 1}
    return tuple(replace(row, status="unsupported", reasons=(*row.reasons, "Repeated donor response identifier"))
                 if row.response_id in repeated else row for row in result)


STRUCTURED = ("members", "effect_targets", "pmids", "urls", "evidence", "reasons")
NUMERIC = ("association_per_u_t", "release_per_t", "scale_u", "residence_t")


def generate(output=TABLE, *, root=None):
    """Write the source-derived TSV and return its typed rows."""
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


@cache
def rosters(path=TABLE):
    """Read the generated TSV without consulting donor modules."""
    result = []
    with Path(path).open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            for key in STRUCTURED:
                row[key] = tuple(json.loads(row[key]))
            for key in NUMERIC:
                row[key] = float(row[key]) if row[key] else None
            row["line"] = int(row["line"]) if row["line"] else None
            row["resident"] = row["resident"] == "True" if row["resident"] else None
            row["members"] = tuple(cpx.Member(*member) for member in row["members"])
            result.append(Roster(**row))
    return tuple(result)
