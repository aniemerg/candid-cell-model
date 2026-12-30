"""A shared COPII ceiling on actual ER-exit requests in the HeLa cell.

The caller owns immature and delivered chains, including first insertion
of the surface transporters and TFRC. Input and output are chain U/h in
one fixed order. An exported assembly consumes its component requests
at its native stoichiometry, so e.g. LAMB1 and ITGB1 are counted once
across alternative cargos. Retained chains remain in the caller's ER
wait. No new cargo, synthesis, retirement, or endocytic cycles are added.

Based on l11_copii, l08_sec13, l11_sar1a/b, l11_sec24c/d and the
compatible bl_cpx cargo rosters. One effective coat cycle represents one
cargo particle or cargo complex, following those donors. It is not one
complete vesicle. Charge one SAR1 GTP per granted cycle, with immediate
release and recycling of the coat. The number of extra SAR1 hydrolyses
or the total size of a natural carrier is not resolved.
"""

from dataclasses import dataclass

import numpy as np

from . import alkali, transferrin, vacuolar
from .energetics import MOLECULES_PER_FMOL


SAR = (("SAR1A", "Q9NR31"), ("SAR1B", "Q9Y6B6"))
SEC23 = (("SEC23A", "Q15436"), ("SEC23B", "Q15437"))
SEC24 = (("SEC24A", "O95486"), ("SEC24B", "O95487"),
         ("SEC24C", "P53992"), ("SEC24D", "O94855"))
GENES = (
    *SAR, *SEC23, *SEC24, ("SEC13", "P55735"), ("SEC31A", "O94979"),
    ("PREB", "Q9HCU5"),  # SEC12
    ("SEC16A", "O15027"), ("SEC23IP", "Q9Y6Y8"),
)
# SEC16B and SEC31B have frozen HeLa RNA but no unique protein input.
# This model uses detected SEC16A and SEC31A. It does not impute
# protein amounts from their transcripts.

CARGO_GENES = (
    ("ITGB1", "P05556"), ("ITGB4", "P16144"), ("ITGB5", "P18084"),
    ("ITGA3", "P26006"), ("ITGA5", "P08648"), ("ITGA6", "P23229"), ("ITGAV", "P06756"),
    ("ITGA1", "P56199"), ("ITGA2", "P17301"), ("ITGA11", "Q9UKX5"),
    ("LAMA1", "P25391"), ("LAMA2", "P24043"), ("LAMA3", "Q16787"),
    ("LAMA4", "Q16363"), ("LAMA5", "O15230"),
    ("LAMB1", "P07942"), ("LAMB2", "P55268"), ("LAMB3", "Q13751"), ("LAMC1", "P11047"),
    ("LAMC2", "Q13753"), ("LAMC3", "Q9Y6N6"),
    ("MATN2", "O00339"), ("MMRN2", "Q9H8L6"), ("EMILIN1", "Q9Y6C2"),
    ("SCARB2", "Q14108"), ("GBA1", "P04062"),
    ("BET1", "O15155"), ("STX5", "Q13190"), ("GOSR2", "O14653"),
    ("PCSK9", "Q8NBP7"), ("SURF4", "O15260"), ("TMED10", "P49755"), ("CDH1", "P12830"),
)

# Generic compatibility leaves paralog selection unresolved (all four
# SEC24s may serve). Only the secretory clients with a route and a live
# consumer are selected, never a resident just because it enters the ER.
# Golgi enzymes from galactose.py and the direct surface owners are in
# the same allocation. TFRC exits as a two-chain equivalent; the other
# individual rows leave cargo clustering unresolved.
DIRECT_CLIENTS = {
    "TFRC": 2, "SLC2A1": 1, "SLC35F2": 1, "SLC30A1": 1, "SLC39A14": 1,
    "SLC35A2": 1, "SLC35A3": 1, "B4GALT1": 1, "B4GALT2": 1, "B4GALT3": 1,
    "B4GALT4": 1, "B4GALT5": 1, "B4GALT7": 1, "B3GALT6": 1, "B3GNT2": 1,
    "GALNT1": 1, "C1GALT1": 1, "ENTPD4": 1, "ENTPD6": 1, "CANT1": 1,
    "CDH1": 1, "SURF4": 1, "TMED10": 1, "SCARB2": 1,
    "DNASE2": 1, "SORT1": 1, "APMAP": 1,
    # Count biosynthetic exits only. Recycling and heteromer site
    # accessibility are handled by the transporters after delivery.
    **dict.fromkeys((
        *alkali.CARGO,
        *(g for g, _ in transferrin.REDUCTION),
        *(g for g, _ in vacuolar.CARGO_ANCHORS),
        "SLC3A2", "SLC7A5", "SLC7A6", "SLC1A4", "SLC7A1", "SLC7A2", "SLC43A1", "SLC43A2",
        "SLC16A10", "SLC38A5", "SLC6A15", "SLC6A9", "SLC36A1", "SLC1A1",
        "SLC38A1", "SLC38A2", "SLC1A5", "SLC16A1", "SLC16A3",
    ), 1),
}
# Folding clients HSPA5, OST, Sec61 and ER lectins stay in the ER and
# do not compete here. CPX-23349 uses GBA1 with a reusable SCARB2
# presentation pool. GBA1's secreted alternative stays outside this
# lysosome-directed delivery capacity (PMID 18022370).
RECEPTOR_CLIENTS = {
    "GBA1": ("SCARB2",),
    # HEK293 experiments and l11_sar1a. PCSK9 uses both SURF4 and TMED10
    # for efficient SEC24A processing (PMC11557686).
    "PCSK9": ("SURF4", "TMED10"),
}

# Each compound cargo uses one rate determined by its whole stoichiometry
# before its coat request. Laminin 511/332 and integrin α6β4/αVβ5 have
# native counterpart routes and compete directly with the CPX variants.
# CPX-1795/1799/1802/1823, etc. are omitted where the full roster lacks
# a unique matched HeLa stock. The table includes low HeLa RNA matches
# as optional cohorts, not as an implied minimum secretion rate.
COMPLEXES = (
    ("CPX-1794", (("ITGA5", 1), ("ITGB1", 1))),
    ("CPX-1797", (("ITGA3", 1), ("ITGB1", 1))),
    ("CPX-1803", (("ITGA6", 1), ("ITGB1", 1))),
    ("CPX-1819", (("ITGAV", 1), ("ITGB1", 1))),
    ("l01_itga1_export", (("ITGA1", 1), ("ITGB1", 1))),
    ("l02_integrin_vii", (("ITGA2", 1), ("ITGB1", 1))),
    ("l02_itga11", (("ITGA11", 1), ("ITGB1", 1))),
    ("l02_hemidesmosome", (("ITGA6", 1), ("ITGB4", 1))),
    ("l06_sdc1_avb5", (("ITGAV", 1), ("ITGB5", 1))),
    ("CPX-1770", (("LAMA1", 1), ("LAMB1", 1), ("LAMC1", 1))),
    ("CPX-1772", (("LAMA1", 1), ("LAMB2", 1), ("LAMC1", 1))),
    ("CPX-1777", (("LAMA4", 1), ("LAMB1", 1), ("LAMC1", 1))),
    ("CPX-1778", (("LAMA4", 1), ("LAMB2", 1), ("LAMC1", 1))),
    ("CPX-1781", (("LAMA2", 1), ("LAMB1", 1), ("LAMC3", 1))),
    ("CPX-1782", (("LAMA4", 1), ("LAMB2", 1), ("LAMC3", 1))),
    ("CPX-1783", (("LAMA5", 1), ("LAMB2", 1), ("LAMC2", 1))),
    ("l09_laminin511", (("LAMA5", 1), ("LAMB1", 1), ("LAMC1", 1))),
    ("l02_laminin332", (("LAMA3", 1), ("LAMB3", 1), ("LAMC2", 1))),
    ("CPX-421", (("EMILIN1", 3),)),
    ("CPX-450", (("MMRN2", 3),)),
    ("CPX-4464", (("MATN2", 4),)),
    # Human COPII reconstitution on semipermeabilized HeLa cells,
    # PMC5007090. Depart as preassembled Syntaxin5/GS27/Bet1.
    ("early_q_snare", (("STX5", 1), ("GOSR2", 1), ("BET1", 1))),
)
EARLY_Q_SNARE = {"STX5", "GOSR2", "BET1"}
OLIGOMERIC_EXIT = frozenset(gene for _, roster in COMPLEXES for gene, _ in roster)


def client_genes(genes):
    """Select dedicated ER-exit clients, preserving the caller's order."""
    genes = tuple(genes)
    present = set(genes)
    selected = (present & DIRECT_CLIENTS.keys()) | (present & RECEPTOR_CLIENTS.keys())
    for _, roster in COMPLEXES:
        components = {gene for gene, _ in roster}
        if components <= present:
            selected.update(components)
    return tuple(gene for gene in genes if gene in selected)


@dataclass(frozen=True)
class CopiiFlux:
    delivered_u_h: np.ndarray
    gtp_to_gdp_fmol_h: float
    readouts: dict
    particles_u_h: np.ndarray  # particle grants in Program.routes order


@dataclass(frozen=True)
class Copii:
    # l11_copii cites mammalian SEC24 exchange half-time 3.9 s
    # (PMID 16431369). This is an exchange, not carrier lifetime. Assume
    # one complete productive capture/release slot per min and a single
    # GTP hydrolyzed per occupied slot. 3% of total capacity is offered
    # to the modeled cargo, a replaceable background-allocation fraction.
    slot_h: float = 60.0
    modeled_capacity_fraction: float = 0.03
    # SEC13 also serves nuclear pores and GATOR2 (l08_sec13). Assume
    # 50% is available for outer-coat assembly. No other cell flux is
    # modified by this reserve. 2 SEC13 and 2 SEC31A per coat edge;
    # one edge-equivalent is the effective reusable slot in the donor.
    sec13_coat_fraction: float = 0.5
    # SEC16A organizes ERES instead of leaving with each vesicle
    # (l11_sec16_coat). One scaffold supports eight slots, an estimate.
    slots_per_sec16: float = 8.0
    # SEC23IP promotes outer-coat assembly (l11_sec23ip_edge). Assume the
    # 50% slower bare rate in the donor and a 0.1 µM contact midpoint.
    sec23ip_half_u: float = 0.1
    # SEC12 exchanges SAR1 GDP for GTP (l11_sar1a/b). Use replaceable
    # effective exchange/scission scales, not the basal purified SAR1
    # hydrolysis per mg in PMID 36369712. Nucleotide terms model access
    # to a common cytosolic pool without reserving a second nucleotide.
    sec12_exchange_h: float = 600.0
    gtp_half_mM: float = 0.02
    gdp_compete_mM: float = 0.02
    # SCARB2, SURF4 and TMED10 occupations/return outside the scoped
    # exit step are unresolved. 10% accessible at ER exit and an
    # assumed mean 15 min receptor reuse bound the dependent routes.
    receptor_eligible: float = 0.1
    receptor_reuse_h: float = 4.0

    def program(self, names, reference_active_u, *, copies_per_u,
                reference_gtp_mM, reference_gdp_mM):
        return Program(self, names, reference_active_u, copies_per_u,
                       reference_gtp_mM, reference_gdp_mM)


class Program:
    def __init__(self, config, names, reference_active_u, copies_per_u,
                 reference_gtp_mM, reference_gdp_mM):
        self.config = config
        self.names = tuple(names)
        self.fmol_per_u = copies_per_u / MOLECULES_PER_FMOL
        self.index = {g: i for i, g in enumerate(self.names)}
        if len(self.index) != len(self.names):
            raise ValueError("Specify each COPII client only once")
        selected = set(client_genes(self.names))
        self._selected = np.array([g in selected for g in self.names], dtype=bool)
        routes = [
            (g, ((g, count),), (1, 1, 1, 1), ())
            for g, count in DIRECT_CLIENTS.items() if g in self.index
        ]
        routes.extend(
            (tag, roster, (0, 0, 1, 1) if tag == "early_q_snare" else (1, 1, 1, 1), ())
            for tag, roster in COMPLEXES if all(g in self.index for g, _ in roster)
        )
        routes.extend(
            (g, ((g, 1),), (1, 0, 0, 0) if g == "PCSK9" else (1, 1, 1, 1), partners)
            for g, partners in RECEPTOR_CLIENTS.items() if g in self.index
        )
        self.routes = tuple(tag for tag, *_ in routes)
        self.stoich = np.zeros((len(routes), len(self.names)))
        for i, (_, roster, _, _) in enumerate(routes):
            for gene, quantity in roster:
                self.stoich[i, self.index[gene]] = quantity
        self.requires = self.stoich > 0.0
        self.compatible = np.asarray([compatibility for _, _, compatibility, _ in routes],
                                     dtype=bool).reshape(len(routes), len(SEC24))
        self.receptors = tuple(
            (i, partners) for i, (_, _, _, partners) in enumerate(routes) if partners
        )
        self.reference_capacity_u_h, _ = self._capacities(
            reference_active_u, reference_gtp_mM, reference_gdp_mM
        )

    def _capacities(self, active_u, gtp_mM, gdp_mM):
        c = self.config
        sar = sum(max(0.0, active_u[g]) for g, _ in SAR)
        sec23 = sum(max(0.0, active_u[g]) for g, _ in SEC23)
        sec24 = np.array([max(0.0, active_u[g]) for g, _ in SEC24])
        outer_edge = 0.5 * min(max(0.0, active_u["SEC31A"]),
                               c.sec13_coat_fraction * max(0.0, active_u["SEC13"]))
        sec23ip = max(0.0, active_u["SEC23IP"])
        outer_activity = 0.5 * (1.0 + sec23ip / (sec23ip + c.sec23ip_half_u))
        gtp = max(0.0, gtp_mM)
        shifted_km = c.gtp_half_mM * (1.0 + max(0.0, gdp_mM) / c.gdp_compete_mM)
        nucleotide = gtp / (gtp + shifted_km)
        sar_capacity = (min(c.slot_h * sar, c.sec12_exchange_h * max(0.0, active_u["PREB"]))
                        * nucleotide * c.modeled_capacity_fraction)
        shared = min(sar_capacity, c.slot_h * c.modeled_capacity_fraction * min(
            sec23, outer_edge * outer_activity, c.slots_per_sec16 * max(0.0, active_u["SEC16A"])
        ))
        return shared, c.slot_h * c.modeled_capacity_fraction * sec24

    def flux(self, request_u_h, *, active_u, gtp_mM, gdp_mM):
        """Allocate simultaneous feasible coat cycles to a vector of ER exits."""
        demand = np.maximum(0.0, np.asarray(request_u_h, dtype=float))
        # The requested exits belong to pre-existing stocks. Each
        # prospective assembly's rate is restricted by its scarcest
        # required chain request. Share any oversubscribed chains among
        # the alternative assemblies before evaluating coat occupancy.
        requests = np.min(np.divide(demand, self.stoich, out=np.full_like(self.stoich, np.inf),
                                    where=self.requires), axis=1, initial=np.inf)
        for i, partners in self.receptors:
            usable = min(max(0.0, active_u.get(g, 0.0)) for g in partners)
            limit = self.config.receptor_eligible * self.config.receptor_reuse_h * usable
            requests[i] = min(requests[i], limit)
        required = requests @ self.stoich
        share = np.divide(demand, required, out=np.ones_like(demand), where=required > demand)
        particle_requests = requests * np.min(np.where(self.requires, share, 1.0),
                                               axis=1, initial=1.0)

        shared, available = self._capacities(active_u, gtp_mM, gdp_mM)
        # Match compatible Sec24s by their remaining capacities. When
        # a restricted cargo fills one paralog, retry the demand for
        # flexible cargo against available alternatives. Every pass
        # retires at least one oversubscribed paralog or serves its
        # remaining demand, so four passes are sufficient.
        assigned = np.zeros((len(self.routes), len(SEC24)))
        pending = particle_requests
        for _ in SEC24:
            weighted = self.compatible * available
            total = weighted.sum(axis=1)
            proposals = np.divide(pending, total, out=np.zeros_like(pending),
                                  where=total > 0.0)[:, None] * weighted
            offered = proposals.sum(axis=0)
            grant = np.divide(available, offered, out=np.ones_like(available),
                              where=offered > available)
            passed = proposals * grant
            assigned += passed
            pending = np.maximum(0.0, pending - passed.sum(axis=1))
            available = np.maximum(0.0, available - passed.sum(axis=0))

        potential = float(assigned.sum())
        shared_grant = min(1.0, shared / potential) if potential else 1.0
        assigned *= shared_grant
        particles = assigned.sum(axis=1)
        delivered = particles @ self.stoich + np.where(self._selected, 0.0, demand)
        cycles = float(particles.sum())
        gtp_h = cycles * self.fmol_per_u
        reads = {
            "copii_requested_cycles_u_h": float(particle_requests.sum()),
            "copii_delivered_cycles_u_h": cycles,
            "copii_shared_capacity_u_h": shared,
            "copii_shared_reference_capacity_u_h": self.reference_capacity_u_h,
            "copii_gtp_to_gdp_fmol_h": gtp_h,
            "copii_retained_chain_u_h": float((demand - delivered).sum()),
        }
        reads.update({f"copii_{g.lower()}_cycles_u_h": float(assigned[:, i].sum())
                      for i, (g, _) in enumerate(SEC24)})
        reads.update({f"copii_{tag.lower()}_particles_u_h": value
                      for tag, value in zip(self.routes, particles, strict=True)
                      if tag in {"early_q_snare", "PCSK9", "GBA1"} or tag.startswith("CPX-")})
        return CopiiFlux(delivered, gtp_h, reads, particles)
