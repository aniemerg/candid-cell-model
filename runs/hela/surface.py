"""Physical adhesion among already exported HeLa cargo particles.

COPII grants provide one input per intact heterodimer or matrix assembly.
These states preserve the identities of those subsets of delivered chains.
An adhesion is a subset of one receptor particle and one ligand particle,
with one talin/kindlin pair or one plectin contact. Dissociation and
retirement of either partner release surviving partners without new
translation, assembly, degradation, uptake, or signaling.
"""

from dataclasses import dataclass, fields
import math

import numpy as np

from . import copii


GENES = (("TLN1", "Q9Y490"), ("FERMT2", "Q96AC1"), ("PLEC", "Q15149"))

# Use the same complex tags and stoichiometry as the upstream COPII
# allocator. The identity of each particle survives ER exit.
RECEPTORS = {
    "CPX-1794": "a5b1", "CPX-1797": "a3b1", "CPX-1803": "a6b1", "CPX-1819": "avb1",
    "l01_itga1_export": "a1b1", "l02_integrin_vii": "a2b1", "l02_itga11": "a11b1",
    "l02_hemidesmosome": "a6b4", "l06_sdc1_avb5": "avb5",
}
MATRIX = {
    "CPX-1770": "laminin111", "CPX-1772": "laminin121", "CPX-1777": "laminin411",
    "CPX-1778": "laminin421", "CPX-1781": "laminin213", "CPX-1782": "laminin423",
    "CPX-1783": "laminin522", "l09_laminin511": "laminin511", "l02_laminin332": "laminin332",
    "CPX-421": "emilin1", "CPX-450": "mmrn2", "CPX-4464": "matrilin2",
}
COATINGS = ("fibronectin", "vitronectin", "collagen_i", "collagen_vii")

# Passage into an adhesive contact is an effective near-surface encounter.
# The third field is an operational dissociation amount in U. Nishiuchi
# et al. PMID 16413178 used purified ligands/recombinant integrins. Transfer
# the reported α6β1 ordering (0.73, 7.5, 9.5 nM for 511/521, 332, 111)
# and use effective amounts for the remaining supported edges. LM121 and
# LM421 borrow the α6β1 scale of their β1-containing paralogues, following
# the isoform sensitivity of α6β1 in PMC2658076. All absolute rates use
# the same scenario-specific near-surface normalization.
LINKS = (
    ("a3b1", "laminin332", 0.008), ("a3b1", "laminin511", 0.002),
    ("a6b1", "laminin111", 0.0095), ("a6b1", "laminin121", 0.0095),
    ("a6b1", "laminin332", 0.0075), ("a6b1", "laminin411", 0.050),
    ("a6b1", "laminin421", 0.050), ("a6b1", "laminin511", 0.00073),
    ("a6b4", "laminin332", 0.003), ("a6b4", "laminin511", 0.006),
    # l12_laminin111 and Reactome R-HSA-216048 support contact at the
    # α1 laminin N terminus with α1β1 and α2β1. One effective site per
    # laminin lets these compete with the α6β1 binding route.
    ("a1b1", "laminin111", 0.040), ("a2b1", "laminin111", 0.040),
    # Optional measured or deliberately applied extracellular exposures.
    # Fibronectin α5β1 PMC212714 and αVβ1 PMID 2138612; vitronectin αVβ5
    # l02_vtn_uptake. Collagen routes follow l02_itga11, l02_integrin_vii
    # and the α1β1/α2β1 collagen ligand roster in R-HSA-216045.
    ("a5b1", "fibronectin", 0.012), ("avb1", "fibronectin", 0.030),
    ("avb5", "vitronectin", 0.015), ("a1b1", "collagen_i", 0.035),
    ("a2b1", "collagen_i", 0.020), ("a11b1", "collagen_i", 0.020),
    ("a2b1", "collagen_vii", 0.025),
)


@dataclass(frozen=True)
class Parameters:
    # Reversible effective contact rates in HeLa cytosolic-equivalent U.
    # Passive contact loss and turnover are independently accounted for.
    contact_on_per_u_h: float = 60.0
    assembly_repartition_h: float = 8.0
    # Fraction of the accessible adaptor cohort reserved for the modeled
    # contacts. Use one TLN1 and FERMT2 or one PLEC per stable contact.
    talin_access_fraction: float = 0.30
    kindlin_access_fraction: float = 0.30
    plectin_access_fraction: float = 0.20
    adaptor_half_u: float = 0.020
    # Loss from the local matrix footprint into the untracked extracellular
    # compartment. Loss of an optional coating site is a separate boundary.
    matrix_departure_h: float = 0.035
    coating_departure_h: float = 0.020

    def __post_init__(self):
        entries = (getattr(self, field.name) for field in fields(self))
        if not all(math.isfinite(value) and value >= 0.0 for value in entries):
            raise ValueError("Require finite nonnegative surface rates and amounts")
        if max(self.talin_access_fraction, self.kindlin_access_fraction, self.plectin_access_fraction) > 1.0:
            raise ValueError("Require adaptor fractions in [0, 1]")
        if self.adaptor_half_u <= 0.0:
            raise ValueError("Require positive surface adaptor occupancy scale")


@dataclass(frozen=True)
class SurfaceFlux:
    dstate_h: np.ndarray
    occupied_u: np.ndarray  # in Surface.contacts order
    readouts: dict[str, float]


class Surface:
    """Reversible occupancy on the live subset delivered through COPII."""

    def __init__(self, program, coat_routes, parameters=Parameters()):
        self.p = parameters
        self.coat_routes = tuple(coat_routes)
        if len(set(self.coat_routes)) != len(self.coat_routes):
            raise ValueError("Each COPII particle route must appear once")
        self._name_to_index = {gene: i for i, gene in enumerate(program.names)}
        self._intrinsic = program.intrinsic
        self._reference_growth_h = program.c.growth

        kind = RECEPTORS | MATRIX
        self.route_indices = np.array([i for i, tag in enumerate(self.coat_routes) if tag in kind], dtype=np.intp)
        self.route_tags = tuple(self.coat_routes[i] for i in self.route_indices)
        self.particle_names = tuple(kind[tag] for tag in self.route_tags)
        self.total_names = (*self.particle_names, *COATINGS)
        total_index = {name: i for i, name in enumerate(self.total_names)}
        self.contacts = tuple((rec, lig) for rec, lig, _ in LINKS
                              if rec in total_index and lig in total_index)
        self.receptors = np.array([total_index[rec] for rec, _ in self.contacts], dtype=np.intp)
        self.ligands = np.array([total_index[lig] for _, lig in self.contacts], dtype=np.intp)
        self.plectin_contact = np.array([rec == "a6b4" for rec, _ in self.contacts], dtype=np.intp)
        kd = {(rec, lig): value for rec, lig, value in LINKS}
        self.koff_h = parameters.contact_on_per_u_h * np.array([kd[link] for link in self.contacts])
        self.stages = (*(f"surface_{name}_total_u" for name in self.total_names),
                       *(f"surface_{rec}_{lig}_contact_u" for rec, lig in self.contacts))
        self.size = len(self.stages)
        self._split = len(self.total_names)
        self._external_start = len(self.route_tags)

        # This table is selected from the COPII assembly owner, so each
        # particle retains exactly the same chain stoichiometry downstream.
        rosters = dict(copii.COMPLEXES)
        self._rosters = tuple(rosters[tag] for tag in self.route_tags)
        genes = tuple(sorted({gene for partners in self._rosters for gene, _ in partners}))
        gene_position = {gene: i for i, gene in enumerate(genes)}
        self._constituents = genes
        self._stoich = np.zeros((len(self.route_tags), len(genes)))
        for row, parts in enumerate(self._rosters):
            for gene, count in parts:
                self._stoich[row, gene_position[gene]] = count
        self._edges = self._stoich > 0.0
        self._chain_index = np.array([self._name_to_index[gene] for gene in genes], dtype=np.intp)
        self._adapter_index = np.array([self._name_to_index[gene] for gene, _ in GENES], dtype=np.intp)
        self._matrix_departure_h = np.array([parameters.matrix_departure_h if tag in MATRIX else 0.0
                                            for tag in self.route_tags])

    def _arrivals(self, vector):
        values = np.asarray(vector, dtype=float)
        if values.shape != (len(self.coat_routes),):
            raise ValueError("Surface arrivals must follow COPII particle route order")
        return np.maximum(0.0, values[self.route_indices])

    def _retirement(self, intrinsic_loss_scale):
        intrinsic = self._intrinsic if intrinsic_loss_scale is None else self._intrinsic * intrinsic_loss_scale
        # The first constituent loss ends an available particle. Approximate
        # independent intrinsic hazards for its required chains. The parent
        # still owns all individual chain turnover and recycling.
        per_chain = intrinsic[self._chain_index]
        particle = self._stoich @ per_chain
        adaptor = intrinsic[self._adapter_index]
        return np.r_[particle + self._matrix_departure_h, np.full(len(COATINGS), self.p.coating_departure_h)], adaptor

    def initial(self, reference_particle_arrivals_u_h=None, *, delivered_chain_u, coating_u=None):
        """Initialize unbound subsets from realized/referenced delivery budgets."""
        pool = np.asarray([max(0.0, delivered_chain_u.get(gene, 0.0)) for gene in self._constituents])
        possible = np.min(np.divide(pool, self._stoich, out=np.full_like(self._stoich, np.inf),
                                    where=self._edges), axis=1, initial=np.inf)
        if reference_particle_arrivals_u_h is not None:
            potential = self._arrivals(reference_particle_arrivals_u_h)
            turnover, _ = self._retirement(None)
            hazard = turnover[:self._external_start] + self._reference_growth_h
            stationary = np.divide(potential, hazard, out=possible.copy(), where=hazard > 0.0)
            possible = np.minimum(possible, stationary)
        required = possible @ self._stoich
        share = np.divide(pool, required, out=np.ones_like(pool), where=required > pool)
        particles = possible * np.min(np.where(self._edges, share, 1.0), axis=1, initial=1.0)
        coat = coating_u or {}
        if any(name not in COATINGS for name in coat) or not all(
            math.isfinite(value) and value >= 0.0 for value in coat.values()
        ):
            raise ValueError("Specify finite nonnegative accessible coating amounts in U")
        return np.r_[particles, [coat.get(name, 0.0) for name in COATINGS], np.zeros(len(self.contacts))]

    def flux(self, state, *, particle_arrivals_u_h, active_u, growth_h, intrinsic_loss_scale=None):
        p = self.p
        total = np.maximum(0.0, state[:self._split])
        bound = np.maximum(0.0, state[self._split:])
        occupied_receptor = np.bincount(self.receptors, bound, minlength=self._split)
        occupied_ligand = np.bincount(self.ligands, bound, minlength=self._split)
        occupied_adaptor = np.bincount(self.plectin_contact, bound, minlength=2)
        adaptor = np.array([min(p.talin_access_fraction * max(0.0, active_u.get("TLN1", 0.0)),
                               p.kindlin_access_fraction * max(0.0, active_u.get("FERMT2", 0.0))),
                            p.plectin_access_fraction * max(0.0, active_u.get("PLEC", 0.0))])
        free_receptor = np.maximum(0.0, total - occupied_receptor)
        free_ligand = np.maximum(0.0, total - occupied_ligand)
        free_adaptor = np.maximum(0.0, adaptor - occupied_adaptor)[self.plectin_contact]
        on = (p.contact_on_per_u_h * free_receptor[self.receptors] * free_ligand[self.ligands]
              * free_adaptor / (p.adaptor_half_u + free_adaptor))
        retirement, adaptor_loss = self._retirement(intrinsic_loss_scale)
        adaptor_pair_loss = np.array([adaptor_loss[0] + adaptor_loss[1], adaptor_loss[2]])
        # Termination on either constituent's loss leaves the surviving
        # piece in its existing total and therefore returns it to free access.
        hazard = (self.koff_h + retirement[self.receptors] + retirement[self.ligands]
                  + adaptor_pair_loss[self.plectin_contact] + growth_h)
        adaptor_fraction = np.divide(adaptor, occupied_adaptor, out=np.ones(2),
                                     where=occupied_adaptor > adaptor)
        d_bound = on - (hazard + p.assembly_repartition_h * (1.0 - adaptor_fraction[self.plectin_contact])) * bound
        d_total = -(retirement + growth_h) * total
        d_total[:self._external_start] += self._arrivals(particle_arrivals_u_h)
        return SurfaceFlux(
            np.r_[d_total, d_bound], bound,
            {"surface_adhesions_u": float(bound.sum()),
             "surface_talin_kindlin_contacts_u": float(occupied_adaptor[0]),
             "surface_plectin_contacts_u": float(occupied_adaptor[1]),
             "surface_contact_formation_u_h": float(on.sum()),
             "surface_contact_dissociation_u_h": float(self.koff_h @ bound),
             "surface_local_matrix_departure_u_h": float(self._matrix_departure_h @ total[:self._external_start]),
             **{f"surface_{rec}_{lig}_bound_u": float(count)
                for (rec, lig), count in zip(self.contacts, bound, strict=True)},
             **{name: float(amount) for name, amount in zip(self.stages[:self._split], total, strict=True)}})
