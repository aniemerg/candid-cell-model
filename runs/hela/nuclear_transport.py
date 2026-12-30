"""Shared nuclear entry, Ran recycling and pore allocation.

Amounts are competent HeLa chain U, rates U/h. The caller owns cargo waits,
protein totals, nucleotide pools and RNA export. This module owns no stocks.
Capture, release and recycling are assumed fast relative to chain arrival.
The requests are the existing terminal wait rates, not new synthesis.

GNL2 binds importin beta (PMID 21495629, l05_gnl2). RBM4 binding to TNPO3
and release by Ran-GTP are described in UniProt Q9BWF3 and l06_rbm4.
Other declared nuclear entry waits have no uniquely assigned receptor.
Their pooled classical-import route is a replaceable hypothesis, not a
gene-specific receptor assignment. Direct beta and classical alpha/beta
traffic compete for the same KPNB1 sites. KPNA1 and KPNA2 represent the
matched alpha pool; other alphas, passive diffusion and piggyback routes
are unresolved. TNPO3 serves the explicit RBM4 route only.

The donor l08_ran_import uses NTF2, RCC1 and the NUP62/58/54 channel.
RCC1 exchange, RANGAP1-assisted hydrolysis and NUTF2 return complete a
Ran cycle. One Ran-GTP hydrolysis per granted protein import is assumed.
RANBP1 is conservatively required once per cycle. The GTP-to-GDP debit
is reported to the caller, which owns nucleotide and phosphate balances.
NXF1/NXT1 RNA export is Ran independent. It shares pore capacity but
does not incur this GTP charge.

The donor l08_nup62 uses 32 copies of the central channel trimer per
pore. Use 32 NUP93 scaffold equivalents too. This is an effective pore
ceiling, not a count of assembled NPCs measured in HeLa. Transport
cycles per receptor and pore, availability fractions and relative RNA
slot use are replaceable assumptions. Nuclear RNA gets first reservation;
the caller must apply its granted/requested ratio to RNA passage.
"""

from dataclasses import dataclass

import numpy as np

from runs.expression_sources import NUCLEAR_CARRIERS
from .energetics import MOLECULES_PER_FMOL
from . import promotion, protein_pairs


GENES = (
    ("KPNB1", "Q14974"), ("TNPO3", "Q9Y5L0"),
    ("KPNA1", "P52294"), ("KPNA2", "P52292"),
    ("RAN", "P62826"), ("RANBP1", "P43487"), ("RANGAP1", "P46060"),
    ("NUTF2", "P61970"), ("RCC1", "P18754"),
    ("NUP62", "P37198"), ("NUP58", "Q9BVL2"), ("NUP54", "Q7Z3B4"),
    ("NUP93", "Q8N1F7"),
)


@dataclass(frozen=True)
class TransportFlux:
    delivered_u_h: np.ndarray
    rna_pore_granted_u_h: float
    gtp_to_gdp_fmol_h: float
    readouts: dict
    unused_capacity_u_h: float


@dataclass(frozen=True)
class NuclearTransport:
    reference_u: dict
    copies_per_u: float
    receptor_fraction: float = 0.1
    receptor_reuse_h: float = 60.
    ran_cycle_h: float = 60.
    enzyme_turnover_h: float = 600.
    pore_turnover_h: float = 3600.
    rna_slots: float = 4.
    nucleotide_half_mM: float = 0.02

    def program(self, genes):
        return Program(self, genes)


class Program:
    def __init__(self, config, genes):
        self.config = config
        self.genes = tuple(genes)
        if len(set(self.genes)) != len(self.genes):
            raise ValueError("Duplicate nuclear cargo")
        layouts = promotion.deliveries()
        assembled = promotion.assemblies()
        for gene in self.genes:
            # Infer one classical entry before pairing when the donor
            # declares the homomer in the nucleus without a chain route.
            nuclear_particle = gene in assembled and assembled[gene].location == "nucleus"
            declared = gene in layouts and "nuclear_entry" in layouts[gene].stages
            if not (nuclear_particle or declared or gene in protein_pairs.NUCLEAR_ENTRY):
                raise ValueError(f"No declared nuclear entry for {gene}")
        # A generic row has no assigned molecular receptor.
        self.beta = np.array([NUCLEAR_CARRIERS.get(g) == "KPNB1" for g in self.genes], dtype=bool)
        self.ton = np.array([NUCLEAR_CARRIERS.get(g) == "TNPO3" for g in self.genes], dtype=bool)
        self.generic = ~(self.beta | self.ton)
        for gene in dict(GENES):
            if config.reference_u.get(gene, 0.) <= 0.:
                raise ValueError(f"Missing positive reference nuclear transport chain {gene}")

    def flux(self, active_u, cargo_u, requests_u_h, *, gtp_mM, gdp_mM,
             rna_pore_request_u_h=0.):
        """Allocate requested terminal chain exits. All returns are per hour.

        cargo_u is the amount in each actual nuclear-entry wait, not the
        mature nuclear chain total. Requests and cargo follow self.genes.
        A chain can occupy at most one receptor per transport cycle.
        """
        c = self.config
        a = {g: max(0., active_u[g]) for g, _ in GENES}
        request = np.maximum(0., np.asarray(requests_u_h, dtype=float))
        cargo = np.maximum(0., np.asarray(cargo_u, dtype=float))
        if request.shape != (len(self.genes),) or cargo.shape != request.shape:
            raise ValueError("Nuclear cargo and requests must match the route roster")

        # Effective receptor occupancy cannot exceed the number of actual
        # waiting chains. A site can recycle once per assumed minute.
        eligible = np.minimum(request, cargo * c.receptor_reuse_h)
        alpha = c.receptor_fraction * (a["KPNA1"] + a["KPNA2"]) * c.receptor_reuse_h
        generic = float(eligible[self.generic].sum())
        if generic > alpha:
            eligible[self.generic] *= alpha / generic
        beta = self.beta | self.generic
        beta_cap = c.receptor_fraction * a["KPNB1"] * c.receptor_reuse_h
        beta_demand = float(eligible[beta].sum())
        if beta_demand > beta_cap:
            eligible[beta] *= beta_cap / beta_demand
        ton_cap = c.receptor_fraction * a["TNPO3"] * c.receptor_reuse_h
        ton_demand = float(eligible[self.ton].sum())
        if ton_demand > ton_cap:
            eligible[self.ton] *= ton_cap / ton_demand

        # Free GTP and GDP compete at the exchange step. This is an
        # occupancy approximation, with the nucleotide affinity scale
        # assumed rather than measured in the intact cell.
        gtp = max(0., gtp_mM)
        gdp = max(0., gdp_mM)
        exchange = gtp / (gtp + gdp + c.nucleotide_half_mM)
        ran_cap = min(a["RAN"] * c.ran_cycle_h,
                      a["NUTF2"] * c.ran_cycle_h,
                      a["RANBP1"] * c.ran_cycle_h,
                      a["RANGAP1"] * c.enzyme_turnover_h,
                      a["RCC1"] * c.enzyme_turnover_h * exchange)
        pores = min(a[g] for g in ("NUP62", "NUP58", "NUP54", "NUP93")) / 32.
        pore_cap = pores * c.pore_turnover_h
        rna_request = max(0., rna_pore_request_u_h)
        rna_grant = min(rna_request, pore_cap / c.rna_slots)
        free_pore = max(0., pore_cap - rna_grant * c.rna_slots)
        protein_cap = min(ran_cap, free_pore)
        demand = float(eligible.sum())
        granted = eligible * (min(1., protein_cap / demand) if demand > 0. else 1.)
        total = float(granted.sum())
        return TransportFlux(
            granted, rna_grant, total * c.copies_per_u / MOLECULES_PER_FMOL,
            {
                "nuclear_import_request_u_h": float(request.sum()),
                "nuclear_import_granted_u_h": total,
                "nuclear_import_ran_capacity_u_h": ran_cap,
                "nuclear_import_pore_capacity_u_h": pore_cap,
                "nuclear_import_rna_reserved_u_h": rna_grant * c.rna_slots,
                "nuclear_import_rna_granted_u_h": rna_grant,
                "nuclear_import_kpnb1_requested_u_h": beta_demand,
                "nuclear_import_tnpo3_requested_u_h": ton_demand,
                "nuclear_import_generic_requested_u_h": generic,
            }, max(0., protein_cap - total),
        )
