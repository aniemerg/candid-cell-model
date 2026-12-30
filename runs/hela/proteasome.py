"""Finite proteasome service on named and eligible delivered HeLa clients.

SC03 l09_turnover and l09_psmg3 use shared recyclable processing slots.
Here slots are assembled projections of delivered chains and each client
has one parent turnover owner. Rapid allocation computes the supported
share of that owner's loss. Substrate loading and resetting are effective
throughput, with tag and slot occupancy reported as subsets. No component
produces protein, clears protein a second time, or produces recycled
amino acids here. Those fluxes follow the common turnover derivative.

The optional broad route uses only individually tracked chains whose shared
delivery route terminates in cytosol or nucleus, excluding named clients.
Unresolved bulk cohorts and mitochondrial, ER, membrane and lysosomal
destinations retain their original effective loss. No localization is
inferred merely from absence of a route. Delivered amounts and the upstream
hazard multiplier are supplied as full Program vectors.
"""

from dataclasses import dataclass, fields
import math

import numpy as np

from .energetics import MOLECULES_PER_FMOL


# Two copies of each 20S component, and one copy per modeled 19S cap.
# Complex Portal CPX-8841/9022/9082; human structures doi:10.1038/nsmb.3273
# and PMC4948313. SEM1/Rpn15 is represented by the bounded partner below.
CORE = (("PSMA1", "P25786"), ("PSMA2", "P25787"), ("PSMA3", "P25788"),
        ("PSMA4", "P25789"), ("PSMA5", "P28066"), ("PSMA6", "P60900"), ("PSMA7", "O14818"),
        ("PSMB1", "P20618"), ("PSMB2", "P49721"), ("PSMB3", "P49720"),
        ("PSMB4", "P28070"), ("PSMB5", "P28074"), ("PSMB6", "P28072"), ("PSMB7", "Q99436"))
CAP19 = (("PSMC1", "P62191"), ("PSMC2", "P35998"), ("PSMC3", "P17980"),
         ("PSMC4", "P43686"), ("PSMC5", "P62195"), ("PSMC6", "P62333"),
         ("PSMD1", "Q99460"), ("PSMD2", "Q13200"), ("PSMD3", "O43242"),
         ("PSMD4", "P55036"), ("PSMD6", "Q15008"), ("PSMD7", "P51665"),
         ("PSMD8", "P48556"), ("PSMD11", "O00231"), ("PSMD12", "O00232"),
         ("PSMD13", "Q9UNM6"), ("PSMD14", "O00487"))
CAPS = (("PSME1", "Q06323"), ("PSME2", "Q9UL46"), ("PSME3", "P61289"), ("PSME4", "Q14997"))
ASSEMBLY = (("PSMG1", "O95456"), ("PSMG2", "Q969U7"), ("PSMG3", "Q9BT73"),
            ("PSMG4", "Q5JS54"), ("POMP", "Q9Y244"))
TAGGING = (("UBA1", "P22314"), ("UBE2D1", "P51668"), ("UBE2D2", "P62837"),
           ("UBE2D3", "P61077"), ("UBE2K", "P61086"), ("UBE2R2", "Q712K3"),
           ("UBE2G2", "P60604"))
MACHINERY = (*CORE, *CAP19, *CAPS, *ASSEMBLY, *TAGGING)
E2 = tuple(gene for gene, _ in TAGGING if gene != "UBA1")
LIGASES = (("SMURF1", "Q9HCE7"), ("SMURF2", "Q9HAU4"), ("STUB1", "Q9UNE7"),
           ("UBE4B", "O95155"), ("KLHL15", "Q96M94"), ("ANAPC11", "Q9NYG5"),
           ("FBXW7", "Q969H0"), ("FBXL15", "Q9H469"), ("BTRC", "Q9Y297"),
           ("HERC1", "Q15751"), ("NEDD4L", "Q96PU5"), ("KLHL12", "Q53G59"),
           ("MARCHF6", "O60337"), ("RNF6", "Q9Y252"), ("CBL", "P22681"),
           ("ASB7", "Q9H672"), ("SPOP", "O43791"), ("RFFL", "Q8WZ73"), ("KEAP1", "Q14145"))

TAGGED, REG_GAMMA = range(2)


@dataclass(frozen=True)
class Client:
    gene: str
    accession: str
    donor: str  # module name under runs/contributions
    gate: str | None = None  # available ligase or substrate adaptor, other partners buffered
    route: int = TAGGED


# Only exact HeLa protein/RNA pairs with an explicitly supported native
# degradation route. Some donor routes require ligand or degron states not
# separately modeled in HeLa. Their accessible fractions are included in
# the replaceable share of the measured intrinsic loss, not fitted anew.
# The usable pathway is cytosolic/nuclear full-chain disposal. Receptor
# fragment processing, mitochondrial import/disposal, and bulk are omitted.
CLIENTS = (
    Client("SMAD1", "Q15797", "l09_smurf1_smad", "SMURF1"),
    Client("SMAD2", "Q15796", "l09_smad2_proteasome", "SMURF2"),
    Client("SMAD3", "P84022", "l09b_smad3_proteasome", "STUB1"),
    Client("SMAD5", "Q99717", "l09_smurf1_smad", "SMURF1"),
    Client("SMAD9", "O15198", "l09_smurf1_smad", "SMURF1"),
    Client("PTEN", "P60484", "l09_pten_proteasome", "STUB1"),
    Client("TRA2A", "Q13595", "l04_tra2a", "UBE4B"),
    Client("PPP2R5B", "Q15173", "l05_b56b_klhl15", "KLHL15"),
    Client("UBE2C", "O00762", "l09_apc_e2_loss", "ANAPC11"),
    Client("UBE2S", "Q16763", "l09_apc_e2_loss", "ANAPC11"),
    Client("SMURF1", "Q9HCE7", "l09_fbxl15", "FBXL15"),
    Client("RAF1", "P04049", "l09_herc1", "HERC1"),
    Client("ULK1", "O75385", "l09_nedd4l", "NEDD4L"),
    Client("DVL1", "O14640", "l09b_klhl12_dvl1", "KLHL12"),
    Client("DVL2", "O14641", "l09_klhl12", "KLHL12"),
    Client("DVL3", "Q92997", "l09_klhl12", "KLHL12"),
    Client("CDC25B", "P30305", "l10_cdc25b_ccna"),
    Client("PLIN2", "Q99541", "l11_marchf6_plin2", "MARCHF6"),
    Client("LIMK1", "P53667", "l12_rnf6_limk1", "RNF6"),
    Client("FERMT2", "Q96AC1", "l12_smurf1_kindlin", "SMURF1"),
    Client("SPRY2", "O43597", "l12_spry2", "CBL"),
    Client("PSRC1", "Q6PGN9", "l02b_asb7_psrc1", "ASB7"),
    Client("TCHP", "Q9BT92", "l01_kctd17_tchp"),
    Client("TBCB", "Q99426", "l01_gan_tbcb"),
    Client("MED13", "Q9UHV7", "l04_med13_loss", "FBXW7"),
    Client("IREB2", "P48200", "l06_fbxl5_ireb2"),
    Client("CCNA2", "P20248", "l09_ccna2", "ANAPC11"),
    Client("CCNB1", "P14635", "l09_ccnb1", "ANAPC11"),
    Client("CCNE1", "P24864", "l09_fbxw7", "FBXW7"),
    Client("WEE1", "P30291", "l06_wee1_turnover"),
    Client("AURKA", "O14965", "l09_fbxl7"),
    Client("MYC", "P01106", "l09_fbxw7", "FBXW7"),
    Client("DEPTOR", "Q8TB45", "l09_deptor", "BTRC"),
    Client("PTTG1", "O95997", "l09_securin", "ANAPC11"),
    Client("FZR1", "Q9UM11", "l09_fzr1_auto", "ANAPC11"),
    Client("NFE2L2", "Q16236", "l09_keap1", "KEAP1"),
    Client("DIXDC1", "Q155Q3", "l01_dixdc1_loss"),
    Client("PRR5L", "Q6MZQ0", "l01_prr5l", "RFFL"),
    Client("GLI3", "P10071", "l09_gli3_spop_loss", "SPOP"),
    Client("CDKN1A", "P38936", "l09_psme3", route=REG_GAMMA),
)
GENES = (*MACHINERY, *LIGASES,
         *((client.gene, client.accession) for client in CLIENTS if client.gene != "SMURF1"))


@dataclass(frozen=True)
class Parameters:
    # Part of each named inherent loss assigned to this service. The rest
    # remains in the original effective protein turnover owner.
    tagged_loss_fraction: float = 0.65
    p21_gamma_loss_fraction: float = 0.35
    # Human fibroblast inhibitor pulse-chase assigned about 40–60% of
    # short-lived protein loss to proteasomes (PMID 12672457).
    # Use 0.5 as a replaceable share of eligible intrinsic loss, not a
    # measured HeLa fraction or an allocation of all protein mass.
    broad_loss_fraction: float = 0.50
    core_assembly_fraction: float = 0.85
    cap_assembly_fraction: float = 0.85
    # POMP and both PAC pairs are maturation factors. Fast effective
    # availability is used rather than separate subunit or synthesis states.
    maturation_half_u: float = 0.030
    sem1_boundary_u: float = 1.0
    reference_spare: float = 1.30
    # About 20 s per 300-aa ubiquitinated titin substrate in vitro
    # (https://pmc.ncbi.nlm.nih.gov/articles/PMC6770211/). The 15 s
    # ceiling is an optimistic effective service assumption, not a HeLa kcat.
    processing_ceiling_h: float = 240.0
    e1_ceiling_h: float = 1000.0
    # HeLa proteomics (PMC11136510) estimates 4.54e7 ubiquitins/cell,
    # with about 20% unconjugated. Assign 10% of that unconjugated reserve
    # to the named client projection. DUBs return one tag per ubiquitin
    # activated. Residence and chain length are effective assumptions.
    ubiquitin_total_copies: float = 4.54e7
    ubiquitin_access_fraction: float = 0.02
    ubiquitins_per_client: float = 4.0
    ubiquitin_recycle_h: float = 48.0
    # Mammalian purified 26S used about 50–80 ATP per ubiquitinated DHFR
    # (PMC3790020). For varying substrate sizes use a replaceable bulk
    # cost of one ATP per six residues plus 20 ATP per 19S commitment.
    residues_per_atp: float = 6.0
    recognition_atp: float = 20.0

    def __post_init__(self):
        values = (getattr(self, field.name) for field in fields(self))
        if not all(math.isfinite(value) and value >= 0.0 for value in values):
            raise ValueError("Require finite nonnegative proteasome parameters")
        fractions = (self.tagged_loss_fraction, self.p21_gamma_loss_fraction, self.broad_loss_fraction,
                     self.core_assembly_fraction, self.cap_assembly_fraction, self.ubiquitin_access_fraction)
        if max(fractions) > 1.0 or self.reference_spare < 1.0:
            raise ValueError("Require physical occupancy fractions and a reference spare factor at least one")
        if min(self.maturation_half_u, self.residues_per_atp, self.ubiquitin_recycle_h) <= 0.0:
            raise ValueError("Require positive proteasome rate and occupancy scales")


@dataclass(frozen=True)
class ProteasomeFlux:
    intrinsic_loss_scale: np.ndarray
    atp_to_adp_fmol_h: float
    atp_to_amp_fmol_h: float
    ppi_released_fmol_h: float
    processed_fmol_h: np.ndarray  # clients in Proteasome.indices order
    readouts: dict[str, float]


class Proteasome:
    """Assemble one shared core inventory and project service on parent losses."""

    def __init__(self, program, *, reference_u, reference_atp_mM=1.0,
                 parameters=Parameters(), delivery=None):
        if not math.isfinite(reference_atp_mM) or reference_atp_mM <= 0.0:
            raise ValueError("Require positive proteasome reference ATP")
        self.p = parameters
        self._size = len(program.names)
        self.fmol_per_u = program.c.cytosol_pl / 1000.0
        indexed = {client.gene: client for client in CLIENTS}
        self.indices = np.array([i for i, gene in enumerate(program.names) if gene in indexed], dtype=np.intp)
        self.clients = tuple(indexed[program.names[i]] for i in self.indices)
        self.routes = np.array([client.route for client in self.clients], dtype=np.intp)
        self.shares = np.where(self.routes == TAGGED, parameters.tagged_loss_fraction, parameters.p21_gamma_loss_fraction)
        self.reference_loss = program.chains[self.indices] * program.intrinsic[self.indices] / MOLECULES_PER_FMOL
        self.cost_adp = np.where(self.routes == TAGGED,
                                 parameters.recognition_atp + program.length[self.indices] / parameters.residues_per_atp,
                                 0.0)
        self.gates = tuple(client.gate for client in self.clients)
        self.reference_gate = np.array([reference_u.get(gene, 1.0) for gene in self.gates])
        self.reference_gate = np.where(self.reference_gate > 0.0, self.reference_gate, 1.0)
        # Compile once. A route must have a known cytosolic or nuclear
        # destination and no other compartment-entry step. Protein groups
        # without individual identity and delivery are deliberately absent.
        broad, delivered = [], []
        named = set(self.indices)
        if delivery is not None:
            for i, route, ref in zip(delivery.indices, delivery.routes, delivery.reference, strict=True):
                if (i not in named and route.site in ("cytosol", "nucleus")
                        and set(route.waits) <= {"fold", "mature", "nuclear_entry"} and ref > 0.):
                    broad.append(i)
                    delivered.append(ref)
        self.broad_indices = np.asarray(broad, dtype=np.intp)
        self.broad_reference_u = np.asarray(delivered, dtype=float)
        self.broad_loss = (program.chains[self.broad_indices] * program.intrinsic[self.broad_indices]
                           / MOLECULES_PER_FMOL * parameters.broad_loss_fraction)
        self.broad_cost = (parameters.recognition_atp
                           + program.length[self.broad_indices] / parameters.residues_per_atp)
        self.ubiquitin_fmol = (parameters.ubiquitin_total_copies * parameters.ubiquitin_access_fraction
                               * program.c.size_scale / MOLECULES_PER_FMOL)

        reference_load = np.bincount(self.routes, self.reference_loss * self.shares, minlength=2)
        reference_load[TAGGED] += self.broad_loss.sum()
        _, ref_slots, ref_tagging = self._capacity(reference_u, reference_atp_mM)
        self.service_turnover_h = np.divide(parameters.reference_spare * reference_load, ref_slots,
                                            out=np.full(2, parameters.processing_ceiling_h, dtype=float),
                                            where=ref_slots > 0)
        self.service_turnover_h = np.minimum(self.service_turnover_h, parameters.processing_ceiling_h)
        ref_tags_h = parameters.ubiquitins_per_client * reference_load[TAGGED]
        self.tag_turnover_h = (min(parameters.e1_ceiling_h, parameters.reference_spare * ref_tags_h / ref_tagging)
                               if ref_tagging > 0.0 else parameters.e1_ceiling_h)
        # Charge only the reference jobs actually granted by the same
        # capacity limits used in flux(), including the broad route.
        ref_capacity = self.service_turnover_h * ref_slots
        if parameters.ubiquitins_per_client > 0.:
            ref_tag_capacity = min(self.tag_turnover_h * ref_tagging,
                                   self.ubiquitin_fmol * parameters.ubiquitin_recycle_h)
            ref_capacity[TAGGED] = min(ref_capacity[TAGGED],
                                       ref_tag_capacity / parameters.ubiquitins_per_client)
        ref_grant = np.minimum(1., np.divide(ref_capacity, reference_load, out=np.ones(2),
                                            where=reference_load > 0.))
        ref_serviced = self.reference_loss * self.shares * ref_grant[self.routes]
        self.reference_atp_to_adp_fmol_h = float(ref_serviced @ self.cost_adp
                                                + (self.broad_loss @ self.broad_cost) * ref_grant[TAGGED])
        self.reference_atp_to_amp_fmol_h = float(ref_tags_h * ref_grant[TAGGED])

    def _capacity(self, active_u, atp_mM):
        p = self.p
        amounts = {gene: max(0.0, float(active_u.get(gene, 0.0)))
                   for gene, _ in MACHINERY}
        core_ceiling = min(amounts[gene] for gene, _ in CORE) / 2.0
        pac = min(amounts["PSMG1"], amounts["PSMG2"], amounts["PSMG3"], amounts["PSMG4"])
        pomp = amounts["POMP"]
        mature_core_u = (p.core_assembly_fraction * core_ceiling * pac / (pac + p.maturation_half_u)
                         * pomp / (pomp + p.maturation_half_u))
        cap19_u = p.cap_assembly_fraction * min(p.sem1_boundary_u, *(amounts[gene] for gene, _ in CAP19))
        # One cap per operational core. Mixed PA28 alpha/beta heptamers
        # obey a 3:4 or 4:3 roster via the joint ceiling. Double caps and
        # hybrids are collapsed into one available processing slot.
        pa_alpha, pa_beta = amounts["PSME1"], amounts["PSME2"]
        pa28 = min((pa_alpha + pa_beta) / 7.0, min(pa_alpha, pa_beta) / 3.0)
        atp_permission = atp_mM / (atp_mM + 0.20)
        eligible_caps = np.array((cap19_u * atp_permission, 0.35 * amounts["PSME3"] / 7.0,
                                  0.25 * pa28, 0.20 * amounts["PSME4"]))
        # A capped particle reserves one 20S and one cap. No occupation
        # exceeds either stoichiometric budget, and unused caps remain free.
        caps_total = float(eligible_caps.sum())
        capped = eligible_caps * min(1.0, mature_core_u / caps_total) if caps_total else eligible_caps
        tagging_fmol = (min(amounts["UBA1"], sum(amounts[gene] for gene in E2))
                        * atp_permission * self.fmol_per_u)
        return mature_core_u, capped[:2] * self.fmol_per_u, tagging_fmol

    def flux(self, *, active_u, protein, atp_mM, activity=1.0, delivered_u=None,
             intrinsic_hazard_multiplier=None, other_tags_fmol_h=0., ligases=None):
        """Return the existing turnover owner's kinetic multiplier per cohort."""
        if not 0.0 <= activity <= 1.0:
            raise ValueError("Require proteasome activity in [0, 1]")
        p = self.p
        protein = np.maximum(0., np.asarray(protein, dtype=float))
        hazard = (np.ones(self._size) if intrinsic_hazard_multiplier is None else
                  np.asarray(intrinsic_hazard_multiplier, dtype=float))
        if (protein.shape != (self._size,) or hazard.shape != (self._size,)
                or not np.all(np.isfinite(hazard) & (hazard >= 0.))):
            raise ValueError("Require one finite nonnegative hazard multiplier per cohort")
        gate = np.array([active_u.get(gene, ref) for gene, ref in zip(self.gates, self.reference_gate, strict=True)])
        gate = np.maximum(0.0, gate) / self.reference_gate
        if ligases:
            # Where a holoenzyme is resolved, replace the receptor-only
            # proxy without multiplying twice by the same adaptor.
            for j, client in enumerate(self.clients):
                if client.gene in ligases:
                    gate[j] = ligases[client.gene]
        proposed = self.reference_loss * protein[self.indices] * self.shares * gate * hazard[self.indices]
        if delivered_u is None:
            broad_ratio = np.ones(len(self.broad_indices))
        else:
            delivered = np.asarray(delivered_u, dtype=float)
            if delivered.shape != (self._size,) or not np.all(np.isfinite(delivered)):
                raise ValueError("Require a finite delivered U vector in Program order")
            # Delivered amount relative to the reference, divided by the
            # live total-chain ratio, is the relative accessible fraction.
            relative_delivery = np.maximum(0., delivered[self.broad_indices]) / self.broad_reference_u
            broad_ratio = np.divide(relative_delivery, protein[self.broad_indices],
                                    out=np.zeros_like(relative_delivery),
                                    where=protein[self.broad_indices] > 0.)
        broad_proposed = (self.broad_loss * protein[self.broad_indices] * broad_ratio
                          * hazard[self.broad_indices])
        demand = np.bincount(self.routes, proposed, minlength=2)
        demand[TAGGED] += broad_proposed.sum()
        core_u, slots_fmol, tagging = self._capacity(active_u, max(0.0, atp_mM))
        slot_throughput = activity * self.service_turnover_h
        capacity = slot_throughput * slots_fmol
        # Rpn11/PSMD14 is already required in every occupied 19S cap. If
        # recycling or E1/E2 becomes limiting, proportionally grant its
        # clients a smaller part of the same shared service.
        tag_capacity = min(self.tag_turnover_h * tagging, self.ubiquitin_fmol * p.ubiquitin_recycle_h)
        # The PEX5 cycle needs a single tag too. Allocate shared UBA1,
        # E2 and recycled ubiquitin in proportion to feasible requests.
        # The caller charges the granted PEX5 cycles separately.
        tag_demand = other_tags_fmol_h + p.ubiquitins_per_client * min(demand[TAGGED], capacity[TAGGED])
        tag_share = min(1., tag_capacity / tag_demand) if tag_demand > 0. else 1.
        reserved = other_tags_fmol_h * tag_share
        tag_capacity = max(0., tag_capacity - reserved)
        if p.ubiquitins_per_client > 0.0:
            capacity[TAGGED] = min(capacity[TAGGED], tag_capacity / p.ubiquitins_per_client)
        grant = np.minimum(1.0, np.divide(capacity, demand, out=np.ones(2), where=demand > 0.0))
        regulated = gate * grant[self.routes]
        scale = hazard.copy()
        scale[self.indices] *= 1.0 - self.shares + self.shares * regulated
        share = p.broad_loss_fraction
        scale[self.broad_indices] *= 1. - share + share * broad_ratio * grant[TAGGED]
        serviced = proposed * grant[self.routes]
        broad_serviced = broad_proposed * grant[TAGGED]
        completed = np.bincount(self.routes, serviced, minlength=2)
        completed[TAGGED] += broad_serviced.sum()
        tags_fmol_h = float(completed[TAGGED] * p.ubiquitins_per_client)
        bound_ub = (tags_fmol_h + reserved) / p.ubiquitin_recycle_h
        occupied = np.divide(completed, slot_throughput, out=np.zeros(2), where=slot_throughput > 0.0)
        return ProteasomeFlux(
            scale, float(serviced @ self.cost_adp + broad_serviced @ self.broad_cost),
            tags_fmol_h, tags_fmol_h, serviced,
            {"proteasome_clients": float(len(self.clients)),
             "proteasome_broad_clients": float(len(self.broad_indices)),
             "proteasome_broad_completed_fmol_h": float(broad_serviced.sum()),
             "proteasome_20s_assembled_u": core_u,
             "proteasome_26s_slots_fmol": float(slots_fmol[TAGGED]),
             "proteasome_reg_gamma_slots_fmol": float(slots_fmol[REG_GAMMA]),
             "proteasome_26s_occupied_fmol": float(occupied[TAGGED]),
             "proteasome_reg_gamma_occupied_fmol": float(occupied[REG_GAMMA]),
             "proteasome_26s_completed_fmol_h": float(completed[TAGGED]),
             "proteasome_reg_gamma_completed_fmol_h": float(completed[REG_GAMMA]),
             "proteasome_26s_grant": float(grant[TAGGED]),
             "proteasome_reg_gamma_grant": float(grant[REG_GAMMA]),
             "proteasome_ubiquitin_recycled_fmol_h": tags_fmol_h,
             "ubiquitin_tag_share": tag_share,
             "ubiquitin_other_tags_fmol_h": reserved,
             "proteasome_ubiquitin_bound_fmol": bound_ub,
             "proteasome_ubiquitin_free_fmol": self.ubiquitin_fmol - bound_ub})
