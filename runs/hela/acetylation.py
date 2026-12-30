"""Protein N-terminal acetylation of real HeLa translation completions.

The bundled client table is derived by parsing installed bl_nta source as
data. Regenerate with python -m runs.hela.acetylation. Source dosing,
conditional expression, translation and retirement remain in the donor
experiments. Only client identity, NAT class and relative kinetic choices
transfer into the shared HeLa calculation.
"""

import argparse
import ast
import csv
from dataclasses import dataclass
from functools import cache
import math
from pathlib import Path
import re

import numpy as np

from . import promotion
from .energetics import MOLECULES_PER_FMOL


GENES = (
    ("NAA10", "P41227"), ("NAA15", "Q9BXJ9"),
    ("NAA20", "P61599"), ("NAA25", "Q14CX7"),
    ("ACLY", "P53396"), ("ACSS2", "Q9NR19"),
)
DONORS = ("acetyl_coa_fmol", "coa_fmol")
TABLE = Path(__file__).with_name("nta_clients.tsv")
FAMILIES = {"NatA": 0, "NatB": 1}
DONOR_NATS = {"runs.contributions.l05_nata": "NatA", "runs.contributions.l07_natb": "NatB"}


@dataclass(frozen=True)
class Client:
    gene: str
    accession: str
    family: str
    residues: int
    encounter: float
    half: float
    off: float
    turnover: float
    donor_id: str
    source: str
    blocked: str


@cache
def clients() -> tuple[Client, ...]:
    with TABLE.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    for row in rows:
        row["residues"] = int(row["residues"])
        for key in ("encounter", "half", "off", "turnover"):
            row[key] = float(row[key])
    return tuple(Client(**row) for row in rows)


def client_cohorts() -> tuple[tuple[str, str], ...]:
    """Exact HeLa protein and transcript inputs eligible for this chemistry."""
    return tuple((row.gene, row.accession) for row in clients() if not row.blocked)


def _client_row(root, path, catalog, lengths):
    file = path.relative_to(root).as_posix()
    text = path.read_text(encoding="utf-8")
    tree = ast.parse(text, filename=file)
    header = re.match(r"Human\s+(\S+)\s+\(([A-Z0-9]+)\)", ast.get_docstring(tree) or "")
    gene, accession = header.groups() if header else (path.stem.removeprefix("bl_nta_").upper(), "")
    source = file
    residues, encounter, half, off, turnover = 0, 0.0, 0.0, 0.0, 0.0
    family = ""
    blocked = ""
    try:
        calls = (
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == "nascent_acetylation"
        )
        call, = calls
        source = f"{file}:{call.lineno}"
        if header is None or ast.literal_eval(call.args[0]) != gene:
            raise ValueError("Unresolved donor chain identity")
        nat = ast.unparse(call.args[1])
        family, = (
            DONOR_NATS[node.module] for node in tree.body
            if isinstance(node, ast.ImportFrom) and node.module in DONOR_NATS
            and any(alias.name == "active" and (alias.asname or alias.name) == nat for alias in node.names)
        )
        parameters = {kw.arg: kw.value for kw in call.keywords}
        encounter = promotion._rate(parameters["encounter"], -1, -1)
        half = promotion._rate(parameters["half"], 1, 0)
        off = promotion._rate(parameters["off"], 0, -1)
        turnover = promotion._rate(parameters["turnover"], 0, -1)
        record = catalog.get(gene)
        if record is None or record.status not in ("extra", "named"):
            raise ValueError(record.reason if record is not None else "Missing exact HeLa protein and RNA")
        if record.accession != accession:
            raise ValueError("Frozen HeLa accession differs from donor proteoform")
        length, = lengths[accession]
        residues = int(length["aa"])
        completion = promotion._rate(parameters["completion"], 0, -1)
        # Some donors specify an assumed 1/T wait without a length.
        # In those cases the frozen exact-accession length drives HeLa.
        if completion != 1.0 and not math.isclose(completion * residues, 400.0):
            raise ValueError("Frozen HeLa protein length differs from donor translated chain")
        if encounter <= 0.0 or half <= 0.0:
            raise ValueError("Nonpositive donor encounter or acetyl-CoA half-point")
    except (ValueError, TypeError, KeyError) as exc:
        blocked = str(exc)
    return Client(gene, accession, family, residues, encounter, half, off, turnover,
                  path.stem.removeprefix("bl_"), source, blocked)


def generate(root, output):
    """Build the compact client catalog without importing donor components."""
    abundance = promotion._groups(
        root / "calibration/hela/frozen", "abundance/copies.csv.gz", "accession",
    )
    catalog = promotion.bindings()
    rows = [
        _client_row(root, path, catalog, abundance)
        for path in sorted((root / "runs/contributions").glob("bl_nta_*.py"))
    ]
    if len({row.gene for row in rows}) != len(rows):
        raise ValueError("More than one donor N-terminal choice for a client")
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(Client.__dataclass_fields__),
                                delimiter="\t", quoting=csv.QUOTE_ALL, lineterminator="\n")
        writer.writeheader()
        writer.writerows(vars(row) for row in rows)
    return rows


@dataclass(frozen=True)
class AcetylationFlux:
    dstate_h: np.ndarray
    atp_to_amp_fmol_h: float
    atp_to_adp_fmol_h: float
    ppi_released_fmol_h: float
    oxaloacetate_fmol_h: float
    marked_arrival_h: np.ndarray  # copies per cell per hour in client order
    readouts: dict[str, float]


@dataclass(frozen=True)
class Parameters:
    # The NatA/HYPK measurements in PMC6031454 Table 2 (human, purified,
    # H4 peptide) give 10/min and 1.7 µM for donor response. Bare NatA
    # is substantially faster. Use the HYPK-bound proxy without a
    # separate inhibitor state. Human NatB, eLife 9:e57491 Table 2
    # (alpha-synuclein MDVF peptide), gives 9.25/min and 47.28 µM.
    nata_turnover_h: float = 600.0
    natb_turnover_h: float = 555.0
    nata_half_mM: float = 0.0017
    natb_half_mM: float = 0.04728
    # Use a fraction of 1:1 subunit pairs for these tracked substrates.
    # This absorbs variable ribosome access, ligand state and untracked
    # client competition. The encounter/escape scales below are assumed,
    # labelling the source's relative choices in the HeLa clock.
    pair_fraction: float = 0.35
    encounter_per_u_h: float = 1200.0
    escape_reference_h: float = 180.0
    # PMC6031454 discusses 2–13 µM physiological acetyl-CoA. Choose
    # an illustrative 10 µM accessible donor and 30 µM unbound CoA
    # within published cytosolic ranges (doi:10.1038/s42255-025-01358-y).
    initial_acetyl_coa_mM: float = 0.010
    initial_coa_mM: float = 0.030
    # Available cytosolic substrates are buffered for the scenario.
    # Citrate represents supply from the unresolved mitochondrial
    # export route. Acetate can be supplied externally or by recycling.
    citrate_mM: float = 0.10
    acetate_mM: float = 0.10
    acly_turnover_h: float = 24.0
    acss2_turnover_h: float = 72.0
    other_acetyl_transfer_h: float = 1.0

    def __post_init__(self):
        if not all(math.isfinite(x) and x >= 0.0 for x in vars(self).values()):
            raise ValueError("Expected finite nonnegative acetylation amounts and rates")
        if self.pair_fraction > 1.0 or min(self.nata_half_mM, self.natb_half_mM) <= 0.0:
            raise ValueError("Expected a pair fraction and positive donor midpoints")


def saturation(value, half):
    return value / (value + half)


class Acetylation:
    """Tag a subset of existing completed chains, in Program cohort order.

    State is two donor amounts in fmol per cell, followed by modified
    chain copies per cell in self.indices order. The modification loss
    is inherited from the parent protein. No rate reads the modified
    copy numbers except their own first-order losses.
    """

    donor_count = len(DONORS)
    client_slice = slice(donor_count, None)

    def __init__(self, program, p=Parameters(), *, accessions=None):
        self.p = p
        self.cytosol_pl = program.c.cytosol_pl
        self.available = all(gene in program.genes for gene, _ in GENES)
        available = {row.gene: row for row in clients() if not row.blocked} if self.available else {}
        indices, selected = [], []
        for i, gene in enumerate(program.genes):
            row = available.get(gene)
            if row is None or not math.isclose(program.length[i], row.residues):
                continue
            if accessions is not None and accessions.get(gene) != row.accession:
                continue
            indices.append(i)
            selected.append(row)
        self.indices = np.array(indices, dtype=np.intp)
        self.clients = tuple(selected)
        self.genes = tuple(row.gene for row in selected)
        self.size = self.donor_count + len(selected) if self.available else 0
        self.state_names = (*DONORS, *(f"{gene}_acetylated_copies" for gene in self.genes)) if self.size else ()
        self.loss_h = program.intrinsic[self.indices]
        self._chains = program.chains[self.indices]
        self._velocity_h = program.velocity[self.indices]
        self._family = np.array([FAMILIES[row.family] for row in selected], dtype=np.intp)
        self._half_mM = np.array((p.nata_half_mM, p.natb_half_mM))
        self._turnover_h = np.array((p.nata_turnover_h, p.natb_turnover_h))
        self._encounter = p.encounter_per_u_h * np.array([row.encounter for row in selected])
        self._client_half_mM = self._half_mM[self._family] * np.array([row.half / 0.5 for row in selected])
        self._off = p.escape_reference_h * np.array([row.off for row in selected])
        self._client_turnover = self._turnover_h[self._family] * np.array([row.turnover / 2.0 for row in selected])
        self._reports = tuple(
            (self.genes.index(gene), gene) for gene in ("FTL", "CHTOP", "THOC3", "RPA3")
            if gene in self.genes
        )

    def diagonal_h(self, growth_h) -> np.ndarray:
        """Exact local Jacobian diagonal for the modified-chain slice."""
        return -(self.loss_h + growth_h)

    def _mark(self, arrival, acetyl_mM, active_u, engaged):
        p = self.p
        naa10, naa15, naa20, naa25 = (max(0.0, active_u[key]) for key, _ in GENES[:4])
        paired = p.pair_fraction * np.array((min(naa10, naa15), min(naa20, naa25)))
        saturation_client = saturation(acetyl_mM, self._client_half_mM)
        capture_h = self._encounter * paired[self._family]
        completion_h = self._velocity_h
        if engaged is not None:
            completion_h = np.divide(arrival, engaged, out=self._velocity_h.copy(), where=engaged > 0.0)
        # The rapid donor route competes directly with completion. For
        # the held route, completion, binding, escape and transfer are
        # competing hazards. Solve the probability of eventual transfer
        # before completion without adding a second engaged stock.
        rapid_h = capture_h * saturation_client
        bound_transfer_h = self._client_turnover * saturation_client
        numerator = np.where(self._client_turnover > 0.0, capture_h * bound_transfer_h, rapid_h)
        denominator = np.where(
            self._client_turnover > 0.0,
            (capture_h + completion_h) * (bound_transfer_h + completion_h) + completion_h * self._off,
            rapid_h + completion_h,
        )
        chance = np.divide(numerator, denominator, out=np.zeros_like(arrival), where=denominator > 0)
        requested = arrival * chance
        demand = np.bincount(self._family, weights=requested, minlength=len(FAMILIES))
        capacity = (
            paired * (self.cytosol_pl / 1000.0) * MOLECULES_PER_FMOL
            * self._turnover_h * saturation(acetyl_mM, self._half_mM)
        )
        # Smooth proportional grant with a finite site service ceiling.
        grant = np.divide(capacity, capacity + demand, out=np.zeros_like(capacity),
                          where=(capacity + demand) > 0.0)
        return requested * grant[self._family], paired, grant

    def initial(self, *, active_u, growth_h):
        """Seed marked fractions at the balanced completion rate for this pool."""
        if not self.size:
            return np.empty(0)
        loss = self.loss_h + growth_h
        marked, _, _ = self._mark(self._chains * loss, self.p.initial_acetyl_coa_mM, active_u, None)
        copies = np.divide(marked, loss, out=np.zeros_like(marked), where=loss > 0)
        donors = self.cytosol_pl * np.array((self.p.initial_acetyl_coa_mM, self.p.initial_coa_mM))
        return np.concatenate((donors, copies))

    def flux(
        self, state, *, complete_h, active_u, atp_mM, growth_h, engaged_copies=None,
        citrate_mM=None, acetate_mM=None, intrinsic=None,
    ):
        """Return physical donor transfers and marked copy changes on the HeLa clock."""
        if not self.size:
            return AcetylationFlux(np.empty(0), 0.0, 0.0, 0.0, 0.0, np.empty(0), {})
        p, volume = self.p, self.cytosol_pl
        acetyl, coa = np.maximum(state[:self.donor_count], 0.0) / volume
        atp = max(0.0, atp_mM)
        citrate = p.citrate_mM if citrate_mM is None else max(0.0, citrate_mM)
        acetate = p.acetate_mM if acetate_mM is None else max(0.0, acetate_mM)
        arrivals = np.maximum(complete_h[self.indices], 0.0)
        engaged = None if engaged_copies is None else np.maximum(engaged_copies[self.indices], 0.0)
        marked, sites, grant = self._mark(arrivals, acetyl, active_u, engaged)
        transferred = float(marked.sum()) / MOLECULES_PER_FMOL

        # l10_acly, PMID 19286649 human radiometric citrate cleavage:
        # apparent citrate half-point 73.8 µM. ATP and CoA half-points
        # below are effective occupancies. Oxaloacetate is returned as
        # a separate 4-C boundary until a live cytosolic pool is resolved.
        acly = (
            max(0.0, active_u["ACLY"]) * volume / 1000.0 * p.acly_turnover_h
            * saturation(citrate, 0.0738) * saturation(coa, 0.020) * saturation(atp, 0.20)
        )
        # l10_acss2 and PMID 10843999, human ACSS2. Collapse acetyl
        # adenylation and ligation into one cycle at permissive Mg.
        # One acetate, CoA and ATP yield one AcCoA, AMP and PPi.
        acss2 = (
            max(0.0, active_u["ACSS2"]) * volume / 1000.0 * p.acss2_turnover_h
            * saturation(acetate, 0.10) * saturation(coa, 0.020) * saturation(atp, 0.20)
        )
        other = p.other_acetyl_transfer_h * acetyl * volume
        exchange = acly + acss2 - transferred - other
        dilution = growth_h * state[:self.donor_count]
        # External unacylated CoA formation replaces growth dilution at
        # the reference total. CoA is recycled in all modeled transfers.
        coa_replacement = growth_h * volume * (p.initial_coa_mM + p.initial_acetyl_coa_mM)
        d_donors = np.array((exchange, coa_replacement - exchange)) - dilution
        loss = self.loss_h if intrinsic is None else intrinsic[self.indices]
        d_marked = marked - (loss + growth_h) * state[self.client_slice]
        state_h = np.concatenate((d_donors, d_marked))
        readouts = {
            "nta_clients": float(len(self.indices)),
            "nta_acetyl_coa_fmol": float(state[0]),
            "nta_coa_fmol": float(state[1]),
            "nta_nata_active_u": float(sites[0]),
            "nta_natb_active_u": float(sites[1]),
            "nta_nata_capacity_grant": float(grant[0]),
            "nta_natb_capacity_grant": float(grant[1]),
            "nta_citrate_to_acetyl_fmol_h": acly,
            "nta_acetate_to_acetyl_fmol_h": acss2,
            "nta_other_acetyl_transfer_fmol_h": other,
            "nta_chain_acetyl_transfer_fmol_h": transferred,
            "nta_marked_chain_copies": float(state[self.client_slice].sum()),
            "nta_coa_residual_fmol_h": float(d_donors.sum() + dilution.sum() - coa_replacement),
            "nta_carbon_residual_fmol_h": float(
                2.0 * (d_donors[0] + dilution[0] + transferred + other) + 4.0 * acly
                - 6.0 * acly - 2.0 * acss2
            ),
        }
        for index, gene in self._reports:
            readouts[f"nta_{gene}_marked_copies"] = float(state[self.donor_count + index])
            readouts[f"nta_{gene}_marked_arrival_copies_h"] = float(marked[index])
        return AcetylationFlux(state_h, acss2, acly, acss2, acly, marked, readouts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=TABLE)
    args = parser.parse_args()
    rows = generate(promotion.ROOT, args.output)
    compatible = sum(not row.blocked for row in rows)
    print(f"{args.output}: {compatible} compatible and {len(rows) - compatible} unavailable of {len(rows)} clients")


if __name__ == "__main__":
    main()
