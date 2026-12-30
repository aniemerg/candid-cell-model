"""Shared P4HB disulfide transfer and ER redox regeneration in HeLa.

Read selected exchange steps in native bl_fold donors. A delivery wait
still owns its precursor and applies the same productive folding passage.
This module limits the passage based on the live oxidized P4HB site pool
and charges one disulfide equivalent per declared exchange on realized
passage. The glycan-dependent CANX/CALR-PDIA3 service is a distinct owner.

Reduced P4HB follows by difference from the available delivered chains.
ERO1 uses one oxygen per equivalent and produces one H2O2. PRDX4
recovers one disulfide by reducing one peroxide, and reversible GSH/GSSG
exchange provides a redox buffer. The cytosolic glutathione owner receives
opposite signed sulfur transfers and the exported peroxide as a source.
"""

import ast
from dataclasses import dataclass, fields
from functools import cache
import math
from pathlib import Path
import re

import numpy as np

from . import promotion


GENES = (("P4HB", "P07237"), ("ERO1A", "Q96HE7"), ("ERO1B", "Q86YB8"), ("PRDX4", "Q13162"))
STAGES = ("er_p4hb_oxidized_fmol", "er_gsh_fmol", "er_gssg_fmol", "er_h2o2_fmol")
OX, GSH, GSSG, H2O2 = range(len(STAGES))


@dataclass(frozen=True)
class Client:
    gene: str
    accession: str
    documented: int
    inferred: int
    passes: int
    service: float
    source: str


@cache
def clients():
    """Resolve native AST declarations against exact HeLa protein/RNA matches."""
    root = Path(__file__).resolve().parents[2]
    bindings = promotion.bindings()
    rows = {}
    for source in sorted((root / "runs/contributions").glob("bl_fold_*.py")):
        tree = ast.parse(source.read_text(encoding="utf-8"))
        doc = ast.get_docstring(tree) or ""
        identity = re.search(r"Disulfide transfer to human ([\w-]+) \(([A-Z0-9]{6})\)", doc)
        if identity is None:
            continue
        gene, accession = identity.groups()
        match = bindings.get(gene)
        if match is None or match.status not in ("extra", "named") or match.accession != accession:
            continue
        calls = [node for node in ast.walk(tree)
                 if isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                 and node.func.id == "oxidation" and len(node.args) >= 2
                 and isinstance(node.args[0], ast.Constant) and node.args[0].value == gene
                 and isinstance(node.args[1], ast.Tuple)]
        if len(calls) != 1:
            continue
        call = calls[0]
        rate_nodes = call.args[1].elts
        rates = [node.left.value for node in rate_nodes
                 if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div)
                 and isinstance(node.left, ast.Constant) and type(node.left.value) in (int, float)
                 and node.left.value > 0.0]
        if len(rates) != len(rate_nodes) or not rates:
            continue
        evidence = re.search(r"Include\s+(\d+)\s+with publication evidence and\s+(\d+)\s+inferred steps", doc)
        documented, inferred = map(int, evidence.groups()) if evidence else (0, len(rates))
        if documented + inferred != len(rates):
            continue
        row = Client(gene, accession, documented, inferred, len(rates), sum(1.0 / rate for rate in rates),
                     f"{source.relative_to(root).as_posix()}:{call.lineno}")
        if gene in rows:
            raise ValueError(f"Ambiguous oxidative folding donor for {gene}")
        rows[gene] = row
    return rows


def client_routes(genes):
    """Add the same ER queue for existing exact disulfide cargo matches."""
    roster = {*clients(), *(gene for gene, _ in GENES)}
    return {gene: "er" for gene in genes if gene in roster}


@dataclass(frozen=True)
class Parameters:
    # Effective accessible ER water, an assumed fraction of the HeLa ER.
    er_pl: float = 0.060
    # HeLa ER glutathione is measurably more oxidized than cytosol
    # (PMC3830055). Select a local exchangeable 3:1 GSH/GSSG scenario,
    # separate from the larger whole-lumen glutathione estimate.
    initial_gsh_mM: float = 2.4
    initial_gssg_mM: float = 0.8
    initial_h2o2_mM: float = 0.00010
    initial_pdi_oxidized_fraction: float = 0.35
    # One effective disulfide site per available P4HB/PDIA1 chain,
    # l02_ero1b and runs/er_oxidation. Availability is a replaceable
    # fraction assigned to the cohort, not the count of CXXC motifs.
    pdi_access_fraction: float = 0.55
    pdi_loss_h: float = 0.025
    pdi_repartition_h: float = 4.0
    pdi_transfer_h: float = 6.0
    reference_spare: float = 0.20
    # ERO1 unit-site turnover and O2 midpoint are effective scenario
    # values. Native donors support the redox feedback direction only.
    ero1a_h: float = 30.0
    ero1b_h: float = 30.0
    oxygen_half_mM: float = 0.025
    pdi_reduced_half_mM: float = 0.020
    prdx4_h: float = 20.0
    prdx_peroxide_half_mM: float = 0.00020
    pdi_gsh_h: float = 6.0
    pdi_gssg_h: float = 0.10
    pdi_gsh_half_mM: float = 0.50
    pdi_gssg_half_mM: float = 0.30
    # Effective transport conductances times ER water (pL/h). GSH
    # gradient access is supported in yeast by PMID 28918898. Mammalian
    # transporter identity and permeabilities are unresolved. Use a
    # phenomenological GSSG exit path and explicit opposite cytosol flux.
    gsh_exchange_h: float = 0.15
    gssg_exchange_h: float = 0.16
    peroxide_export_h: float = 500.0
    # Direct thiol reaction ~1 M^-1 s^-1 in aqueous buffer (PMC6158072).
    gsh_peroxide_per_mM_h: float = 3.6

    def __post_init__(self):
        values = (getattr(self, field.name) for field in fields(self))
        if not all(math.isfinite(value) and value >= 0.0 for value in values):
            raise ValueError("Require finite nonnegative ER redox amounts and rates")
        positive = (self.er_pl, self.oxygen_half_mM, self.pdi_reduced_half_mM,
                    self.prdx_peroxide_half_mM, self.pdi_gsh_half_mM, self.pdi_gssg_half_mM)
        if min(positive) <= 0.0 or max(self.initial_pdi_oxidized_fraction, self.pdi_access_fraction) > 1.0:
            raise ValueError("Require positive volumes and binding scales, and fractions in [0, 1]")


@dataclass(frozen=True)
class ERRedoxFlux:
    dstate_h: np.ndarray
    cyt_gsh_fmol_h: float
    cyt_gssg_fmol_h: float
    cyt_peroxide_fmol_h: float
    oxygen_used_fmol_h: float
    cargo_disulfide_fmol_h: float
    readouts: dict[str, float]


def _sat(value, half):
    return value / (half + value)


class ERRedox:
    stages = STAGES
    size = len(STAGES)

    def __init__(self, delayed_genes, cytosol_pl, *, reference_active_u, parameters=Parameters(),
                 reference_request_u_h=None):
        if not math.isfinite(cytosol_pl) or cytosol_pl <= 0.0:
            raise ValueError("Require positive cytosolic water volume")
        self.p = parameters
        self.cytosol_pl = cytosol_pl
        self.fmol_per_u = cytosol_pl / 1000.0
        self._names = tuple(delayed_genes)
        roster = clients()
        self.indices = np.array([i for i, gene in enumerate(self._names) if gene in roster], dtype=np.intp)
        self.clients = tuple(roster[self._names[i]] for i in self.indices)
        self.bonds = np.array([row.passes for row in self.clients], dtype=float)
        self.service = np.array([row.service for row in self.clients], dtype=float)
        self.pdi_reference = self._pdi_total(reference_active_u)
        self.transfer_h = parameters.pdi_transfer_h
        if reference_request_u_h is not None:
            offered = self._selected(reference_request_u_h) * self.fmol_per_u
            reference_oxidized = parameters.initial_pdi_oxidized_fraction * self.pdi_reference
            if reference_oxidized > 0:
                reference_load = max(float(offered @ self.service), float(offered @ self.bonds))
                self.transfer_h = max(self.transfer_h, (1.0 + parameters.reference_spare)
                                      * reference_load / reference_oxidized)

    def _selected(self, active):
        vector = np.asarray(active, dtype=float)
        if vector.shape != (len(self._names),):
            raise ValueError("Use the existing Folding delivery-head order")
        return np.maximum(0.0, vector[self.indices])

    def _amount(self, active_u, gene):
        return self.fmol_per_u * max(0.0, active_u.get(gene, 0.0))

    def _pdi_total(self, active_u):
        return self.p.pdi_access_fraction * self._amount(active_u, "P4HB")

    def initial(self):
        p = self.p
        return np.array((p.initial_pdi_oxidized_fraction * self.pdi_reference,
                         p.er_pl * p.initial_gsh_mM, p.er_pl * p.initial_gssg_mM,
                         p.er_pl * p.initial_h2o2_mM))

    def gate(self, state, request_u_h, *, active_u):
        """Grant the shared disulfide capacity before the normal folding service."""
        offers = self._selected(request_u_h) * self.fmol_per_u
        chemical = float(offers @ self.bonds)
        working = float(offers @ self.service)
        demand = max(chemical, working)
        available = min(max(0.0, state[OX]), self._pdi_total(active_u))
        grant = min(1.0, self.transfer_h * available / demand) if demand else 1.0
        result = np.ones(len(self._names))
        result[self.indices] = grant
        return result

    def flux(self, state, *, active_u, delivered_u_h, cyt_gsh_fmol, cyt_gssg_fmol,
             oxygen_mM, growth_h, cyt_h2o2_mM=0.0, pdi_intrinsic_h=None):
        p = self.p
        x = np.maximum(0.0, state)
        gsh, gssg, peroxide = x[GSH:] / p.er_pl
        pdi = self._pdi_total(active_u)
        oxidized = min(pdi, x[OX])
        reduced = max(0.0, pdi - oxidized)
        reduced_mM = reduced / p.er_pl
        oxygen = max(0.0, oxygen_mM)
        cargo = float(self._selected(delivered_u_h) @ self.bonds) * self.fmol_per_u

        # bl_ero1a_feedback and l02_ero1b. Use a single effective
        # reduced-PDI relief of ERO1A autoinhibition. FAD is retained.
        switched = 0.25 + 0.75 * _sat(reduced_mM, p.pdi_reduced_half_mM)
        ero1a = switched * p.ero1a_h * self._amount(active_u, "ERO1A")
        ero1b = p.ero1b_h * self._amount(active_u, "ERO1B")
        reduced_permission = _sat(reduced_mM, p.pdi_reduced_half_mM)
        ero = (ero1a + ero1b) * reduced_permission * _sat(oxygen, p.oxygen_half_mM)
        # l11_prdx4 and PMID 21145486: one H2O2 drives one PDI disulfide.
        prdx = (p.prdx4_h * self._amount(active_u, "PRDX4") * reduced_permission
                * _sat(peroxide, p.prdx_peroxide_half_mM))
        thiol_reduce = p.pdi_gsh_h * oxidized * _sat(gsh, p.pdi_gsh_half_mM) ** 2
        thiol_oxidize = p.pdi_gssg_h * reduced * _sat(gssg, p.pdi_gssg_half_mM)
        direct = p.gsh_peroxide_per_mM_h * gsh * x[H2O2]

        gsh_in = p.er_pl * p.gsh_exchange_h * (max(0.0, cyt_gsh_fmol) / self.cytosol_pl - gsh)
        gssg_in = p.er_pl * p.gssg_exchange_h * (max(0.0, cyt_gssg_fmol) / self.cytosol_pl - gssg)
        # Basal cytosol is a rapid peroxide sink in the existing model.
        # The export window follows the positive ER-to-cytosol gradient.
        # This keeps the flux compatible with the cytosol's positive source.
        peroxide_out = p.er_pl * p.peroxide_export_h * max(0.0, peroxide - max(0.0, cyt_h2o2_mM))
        loss = p.pdi_loss_h if pdi_intrinsic_h is None else max(0.0, pdi_intrinsic_h)
        # Oxidized PDI is a fraction of its existing total. Turnover
        # removes that form at the parent hazard. Rapid repartition
        # handles a live capacity drop and only applies to excess sites.
        pdi_loss = loss * x[OX] + p.pdi_repartition_h * (x[OX] - oxidized)
        oxidized_gsh = thiol_reduce - thiol_oxidize + direct
        dstate = np.array((ero + prdx + thiol_oxidize - thiol_reduce - cargo - pdi_loss,
                           gsh_in - 2.0 * oxidized_gsh, gssg_in + oxidized_gsh,
                           ero - prdx - direct - peroxide_out)) - growth_h * x
        sulfur = float(x[GSH] + 2.0 * x[GSSG])
        oxidant = float(x[OX] + x[GSSG] + x[H2O2])
        sulfur_residual = dstate[GSH] + 2.0 * dstate[GSSG] + growth_h * sulfur - gsh_in - 2.0 * gssg_in
        oxidant_residual = (dstate[OX] + dstate[GSSG] + dstate[H2O2] + growth_h * oxidant + pdi_loss
                            + cargo + peroxide_out - gssg_in - 2.0 * ero)
        return ERRedoxFlux(
            dstate, -gsh_in, -gssg_in, peroxide_out, ero, cargo,
            {"er_redox_clients": float(len(self.clients)),
             "er_redox_declared_bonds": float(self.bonds.sum()),
             "er_redox_documented_bonds": float(sum(client.documented for client in self.clients)),
             "er_redox_p4hb_oxidized_fmol": oxidized,
             "er_redox_p4hb_reduced_fmol": reduced,
             "er_redox_gsh_mM": gsh,
             "er_redox_gssg_mM": gssg,
             "er_redox_h2o2_nM": peroxide * 1e6,
             "er_redox_ero1_fmol_h": ero,
             "er_redox_prdx4_fmol_h": prdx,
             "er_redox_cargo_disulfides_fmol_h": cargo,
             "er_redox_h2o2_to_cyt_fmol_h": peroxide_out,
             "er_redox_gsh_from_cyt_fmol_h": gsh_in,
             "er_redox_gssg_from_cyt_fmol_h": gssg_in,
             "er_redox_sulfur_residual_fmol_h": float(sulfur_residual),
             "er_redox_oxidant_residual_fmol_h": float(oxidant_residual)})
