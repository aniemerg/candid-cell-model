"""Shared import of live HeLa matrix and inner-membrane chain arrivals.

Augment the existing FoldingProgram. Its single allocation still owns TOM,
TIM23/PAM, MPP, small TIM, TIM22 and cytosolic chaperone passages. Delivery
keeps each precursor in its original wait until the passage is granted.
Respiratory and other catalytic consumers read only the delivered amounts.

A small pooled state counts MPP-cleaved leaders competing for PITRM1 and
inhibiting MPP. The small-TIM carrier arm uses reversible docking before
successful insertion. A failed encounter returns cargo to its existing
wait. Existing ATP owners fund productive cycles, and a relative potential
sets the import drive.
"""

from dataclasses import dataclass, fields, replace
import math

import numpy as np

from . import folding, mito_translation, promotion


# Additional exact protein and transcript identities. TIMM23 uses the
# positive exact HeLa-S3 ENCODE ENSG00000265354.3 profile when the grouped
# Nagaraj TIMM23/TIMM23B signal cannot distinguish its locus.
GENES = (("TOMM5", "Q8N4H5"), ("TOMM6", "Q96B49"), ("TOMM7", "Q9P0U1"),
         ("TIMM23", "O14925"), ("TIMM21", "Q9BVV7"), ("TIMM8A", "O60220"),
         ("TIMM13", "Q9Y5L4"), ("PITRM1", "Q5JRX3"))
STAGES = ("matrix_released_presequence_u",)

# l03_timm9 / l03_tomm70 and the individual SLC25 family transport donors.
# Additional SLC25 inner membrane carriers are family assignments for import.
CARRIER_CLIENTS = folding.CARRIER_CLIENTS | frozenset("""
SLC25A28 SLC25A29 SLC25A36 SLC25A37 SLC25A39 SLC25A40 SLC25A44 SLC25A51
""".split())
MATRIX_SORT = frozenset({"COX4I1"})  # l03_timm23_sort, TIMM21/MITRAC
NON_PRESEQUENCE = frozenset({"TIMM8A", "TIMM8B", "TIMM9", "TIMM10", "TIMM10B", "TIMM13",
                             "CHCHD4", "GFER", "MICU1", "SLC25A46"})
PRESEQUENCE = ("tom", "tom20", "tim23", "pam", "mpp")
CARRIER = ("hspa8", "tom", "tom70", "small_tim", "tim22")
CARRIER_TIMM23 = ("tom", "small_tim8", "tim22")  # l03_timm23_import
SORT = ("tom", "tom20", "tim23", "tim21_sort", "mpp")


def matrix_routes(genes):
    """Delivery locations for selected exact donor cargos and known carriers."""
    donor = promotion.deliveries()
    translating = set(mito_translation.matrix_genes(genes))
    routes = {}
    for gene in genes:
        if gene == "TIMM23" or gene in CARRIER_CLIENTS or gene in mito_translation.MEMBRANE_GENES:
            routes[gene] = "inner_membrane"
        elif gene in MATRIX_SORT or gene in folding.MATRIX_CLIENTS or gene == "OTC" or gene in translating:
            routes[gene] = "matrix"
        elif gene not in NON_PRESEQUENCE:
            path = donor.get(gene)
            # An explicit curated branch records the carrier when resolved.
            # Infer the generic presequence pathway for other reported
            # matrix-entry routes in this selected scenario.
            if path is not None and "matrix_entry" in path.stages:
                routes[gene] = "matrix"
    return routes


def _binding_amount(protein, ligand, kd):
    total = protein + ligand + kd
    discriminant = (protein - ligand) ** 2 + kd * (2.0 * (protein + ligand) + kd)
    return 2.0 * protein * ligand / (total + math.sqrt(discriminant))


@dataclass(frozen=True)
class Parameters:
    # l03_pitrm1. Product inhibition and leader digestion share one pool.
    # 0.25 U is an assumed binding scale (about 1 µM for 0.24 pL matrix
    # and 0.94 pL cytosol). Clearance half-point uses the same order as
    # soluble peptide values in PMID 19196155. They are not named leaders.
    reference_leader_u: float = 0.080
    leader_mpp_kd_u: float = 0.25
    leader_pitrm1_half_u: float = 0.25
    pitrm1_turnover_floor_h: float = 6.0
    # Reversible small-TIM handoff projected onto an existing transit
    # wait. Native l03_timm9 gives 1/T insertion. Allow one escape
    # opportunity per two T as an assumed off rate before insertion.
    carrier_insertion_h: float = 6.0
    carrier_escape_h: float = 3.0

    def __post_init__(self):
        values = (getattr(self, field.name) for field in fields(self))
        if not all(math.isfinite(value) and value >= 0.0 for value in values):
            raise ValueError("Require finite nonnegative mitochondrial transport parameters")
        if min(self.leader_mpp_kd_u, self.leader_pitrm1_half_u, self.carrier_insertion_h) <= 0.0:
            raise ValueError("Require positive mitochondrial processing midpoints and carrier insertion rate")


@dataclass(frozen=True)
class ImportFlux:
    multiplier: np.ndarray
    delivered_u_h: np.ndarray
    cyt_atp_to_adp_fmol_h: float
    matrix_atp_to_adp_fmol_h: float
    dleader_u_h: float
    incremental_cyt_atp_to_adp_fmol_h: float
    incremental_matrix_atp_to_adp_fmol_h: float
    readouts: dict[str, float]


class MitochondrialImport:
    """Use one folding grant for all original and newly classified wait heads."""

    stages = STAGES

    def __init__(self, delivery, program, folding_config, *, reference_active_u,
                 reference_matrix_atp_mM=0.50, reference_cyt_atp_mM=None, parameters=Parameters()):
        if reference_cyt_atp_mM is None:
            reference_cyt_atp_mM = folding_config.reference_atp_mM
        if not all(math.isfinite(amount) and amount > 0.0
                   for amount in (reference_matrix_atp_mM, reference_cyt_atp_mM)):
            raise ValueError("Require positive mitochondrial and cytosolic import reference ATP")
        self.p = parameters
        self.reference_matrix_atp_mM = reference_matrix_atp_mM
        self.names = delivery.delayed_genes
        self.reference_growth_h = program.c.growth
        request = delivery.rates[delivery.heads] * delivery.start[delivery.heads]
        lengths = program.length[delivery.indices[delivery.clients]]
        base = folding_config.program(self.names, reference_active_u, request, lengths_aa=lengths)
        self.base_cyt_cost = base.cyt_cost
        self.base_matrix_cost = base.matrix_cost
        routes = matrix_routes(self.names)
        path = promotion.deliveries()
        client_services = []
        self.route_sources = {}
        for gene, route_idx in zip(self.names, delivery.clients, strict=True):
            head = delivery.routes[route_idx].waits[0]
            if gene in MATRIX_SORT and head in ("matrix_entry", "membrane_entry"):
                client_services.append(SORT)
                self.route_sources[gene] = "runs/contributions/l03_timm23_sort.py"
            elif gene in mito_translation.MEMBRANE_GENES:
                # OXA1L carries a cleavable presequence. Treat subsequent
                # inner membrane insertion as part of its import wait.
                client_services.append(PRESEQUENCE)
                self.route_sources[gene] = "https://www.uniprot.org/uniprotkb/Q15070/entry"
            elif head == "matrix_entry" and routes.get(gene) != "inner_membrane":
                client_services.append((*PRESEQUENCE, "hsp60") if gene == "OTC" else PRESEQUENCE)
                self.route_sources[gene] = path[gene].source if gene in path else "runs/hela/folding.py"
            elif routes.get(gene) == "inner_membrane" and head in ("matrix_entry", "membrane_entry"):
                client_services.append(CARRIER_TIMM23 if gene == "TIMM23" else CARRIER)
                self.route_sources[gene] = ("runs/contributions/l03_timm23_import.py" if gene == "TIMM23"
                                            else "runs/contributions/l03_timm9.py")
            elif head == "er_entry" and gene not in folding.CLIENT:
                # Shared translocation and lumenal chaperone work for
                # extra disulfide or coat clients without a subtype.
                client_services.append(("srp", "sec61", "bip"))
            else:
                client_services.append(folding.CLIENT.get(gene, (None, ()))[1])

        # One TOM pore contains one each of five structural subunits
        # (human cryo-EM, doi:10.1038/s41421-020-00198-2). TOM20/70 remain
        # transient receptor arms, shared on the same pore budget.
        services = {service.name: service for service in folding.MACHINERY}
        services["tom"] = replace(services["tom"], groups=(("TOMM40",), ("TOMM22",),
                                                             ("TOMM5",), ("TOMM6",), ("TOMM7",)))
        # TIMM23 participates in the same TIMM17/TIMM50 channel, with a
        # TIMM21-dependent opportunity for lateral sorting. That opportunity
        # cannot make a second TIMM23 channel.
        services["tim23"] = replace(services["tim23"], groups=(("TIMM23",), ("TIMM17A", "TIMM17B"), ("TIMM50",)))
        services["tim21_sort"] = folding.Machinery("tim21_sort", (("TIMM21",),))
        services["small_tim8"] = folding.Machinery("small_tim8", (("TIMM8A",), ("TIMM13",)), divisor=3.0)
        used = {service for selected in client_services for service in selected}
        selected = tuple(service for name, service in services.items() if name in used)
        by_name = {service.name: i for i, service in enumerate(selected)}
        jobs = np.zeros((len(client_services), len(selected)))
        for i, requested in enumerate(client_services):
            for name in requested:
                j = by_name[name]
                jobs[i, j] = max(0.25, lengths[i] / 400.0) if selected[j].length_weighted else 1.0
        needs = jobs > 0.0
        cyt_cost = needs @ np.array([service.cyt_atp for service in selected])
        matrix_cost = needs @ np.array([service.matrix_atp for service in selected])
        self.cleaved = np.array(["mpp" in requested for requested in client_services], dtype=bool)
        self.carrier = np.array(["tim22" in requested for requested in client_services], dtype=bool)
        self.matrix = self.cleaved | self.carrier

        # Fold one finite leader stock into the previous MPP availability.
        # Adjust the same live chains locally and keep parent amounts intact.
        baseline = parameters.reference_leader_u if folding_config.enabled and self.cleaved.any() else 0.0
        self.reference_leader_u = baseline
        effective_ref, free_leader, _ = self._mpp_availability(reference_active_u, baseline)
        native_rate = np.array([service.cycles_h for service in selected])
        capacity_per_site_h = folding_config.free_fraction * native_rate
        if folding_config.enabled:
            reference_sites = (folding._resources(selected, effective_ref)
                               * folding._service_rate_factors(selected, effective_ref))
            request_per_site = np.divide(jobs.T @ request, reference_sites,
                                         out=np.zeros_like(native_rate), where=reference_sites > 0.0)
            capacity_per_site_h = np.maximum(
                capacity_per_site_h, (1.0 + folding_config.reserve_fraction) * request_per_site)
        self.fold = folding.FoldingProgram(folding_config, selected, jobs, needs, cyt_cost, matrix_cost,
                                            capacity_per_site_h, self.matrix, base.glycan_client)
        baseline_clearance = (max(0.0, reference_active_u.get("PITRM1", 0.0)) * free_leader
                              / (parameters.leader_pitrm1_half_u + free_leader))
        reference_flux = self.fold.flux(request, active_u=effective_ref, cyt_atp_mM=reference_cyt_atp_mM,
                                         matrix_atp_mM=reference_matrix_atp_mM, cytosol_pl=program.c.cytosol_pl)
        reference_release = float(reference_flux.delivered_u_h @ self.cleaved)
        required_clearance = max(0.0, reference_release - self.reference_growth_h * baseline)
        self.pitrm1_turnover_h = max(parameters.pitrm1_turnover_floor_h,
                                     required_clearance / baseline_clearance if baseline_clearance else 0.0)

    def initial(self):
        return np.array([self.reference_leader_u])

    def _mpp_availability(self, active_u, leader_u):
        mpp = min(max(0.0, active_u.get("PMPCA", 0.0)), max(0.0, active_u.get("PMPCB", 0.0)))
        occupied = _binding_amount(mpp, leader_u, self.p.leader_mpp_kd_u)
        effective = dict(active_u)
        effective["PMPCA"] = effective["PMPCB"] = mpp - occupied
        return effective, leader_u - occupied, occupied

    def flux(self, request_u_h, *, active_u, cyt_atp_mM, matrix_atp_mM, cytosol_pl,
             matrix_potential=None, er_donor_fraction=1.0, leader_u=None, growth_h=None):
        wanted = np.maximum(0.0, np.asarray(request_u_h, dtype=float))
        if wanted.shape != self.matrix.shape:
            raise ValueError("Import requests must follow the original delivery-head order")
        if not self.fold.config.enabled:
            return ImportFlux(np.ones_like(wanted), wanted, 0.0, 0.0, 0.0, 0.0, 0.0, {})
        leader = self.reference_leader_u if leader_u is None else max(0.0, leader_u)
        growth = self.reference_growth_h if growth_h is None else growth_h
        effective, free_leader, bound_leader = self._mpp_availability(active_u, leader)
        # The square root of matrix ATP/reference ATP is a bounded
        # phenomenological proxy. The caller may supply an independent
        # measured/prepared relative potential when one is available.
        potential = (math.sqrt(min(1.0, max(0.0, matrix_atp_mM / self.reference_matrix_atp_mM)))
                     if matrix_potential is None else min(1.0, max(0.0, matrix_potential)))
        insertion = self.p.carrier_insertion_h * potential
        competing = insertion + self.p.carrier_escape_h
        reference_success = self.p.carrier_insertion_h / (self.p.carrier_insertion_h + self.p.carrier_escape_h)
        docked_success = insertion / competing / reference_success if competing else 0.0
        carrier_gate = np.where(self.carrier, docked_success, 1.0)
        folded = self.fold.flux(wanted * carrier_gate, active_u=effective, cyt_atp_mM=cyt_atp_mM,
                                matrix_atp_mM=matrix_atp_mM, cytosol_pl=cytosol_pl,
                                matrix_potential=potential, er_donor_fraction=er_donor_fraction)
        delivered = folded.delivered_u_h
        release = float(delivered @ self.cleaved)
        digest = (self.pitrm1_turnover_h * max(0.0, active_u.get("PITRM1", 0.0)) * free_leader
                  / (self.p.leader_pitrm1_half_u + free_leader))
        dleader = release - digest - growth * leader
        scale = cytosol_pl / 1000.0
        new_cyt = float(delivered @ (self.fold.cyt_cost - self.base_cyt_cost)) * scale
        new_matrix = float(delivered @ (self.fold.matrix_cost - self.base_matrix_cost)) * scale
        return ImportFlux(folded.multiplier * carrier_gate, delivered, folded.cyt_atp_to_adp_fmol_h,
                          folded.matrix_atp_to_adp_fmol_h, dleader, new_cyt, new_matrix,
                          {**folded.readouts,
                           "fold_delayed_u_h": float((wanted - delivered).sum()),
                           "mitochondrial_presequence_clients": float(self.cleaved.sum()),
                           "mitochondrial_carrier_clients": float(self.carrier.sum()),
                           "mitochondrial_relative_potential": potential,
                           "mitochondrial_presequence_import_u_h": release,
                           "mitochondrial_carrier_inserted_u_h": float(delivered @ self.carrier),
                           "mitochondrial_carrier_deferred_docking_u_h": float(wanted @ (1.0 - carrier_gate)),
                           "mitochondrial_released_leaders_u": leader,
                           "mitochondrial_mpp_bound_leader_u": bound_leader,
                           "mitochondrial_pitrm1_digested_u_h": digest,
                           "mitochondrial_new_cyt_atp_to_adp_fmol_h": new_cyt,
                           "mitochondrial_new_matrix_atp_to_adp_fmol_h": new_matrix})
