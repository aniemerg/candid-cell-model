"""ER lectin folding and conditional reglucosylation for declared clients.

Use the exact HeLa/OST joins in er_glycans.clients. The source
bl_lectin_* declares one exposed sentinel glycan, optional UGGT1/2
re-entry and a bypass. A glycan site does not establish a measured
folding requirement. The source bl_fold_* describes disulfide
exchange by PDIA1; here its documented exchanges identify candidates
for an additional lectin-associated PDIA3 encounter, as in l02_pdia3.
The PDIA1 oxidation itself is not charged again.

CANX and CALR bind one Glc1 glycan. Their affinities are pooled at
equal accessibility, following the donor l02_calr. This is a
quasi-equilibrium approximation to capture and release; calcium is
buffered. The 0.9 U dissociation scale, 6/h residence turnover and
0.9/T dissociation follow the illustrative l02_pdia3 scales. A
reference-normalized capture factor preserves the original delivery
clock while a shared site ceiling limits simultaneous passage.
No new protein, glycan, or synthesis state is introduced.

The conditional UGGT substrate sets derive from Adams et al.,
doi:10.7554/eLife.63997, human glycoproteomics, and the matching
bl_lectin declarations. A repeat is an assumed fraction of successful
glycan transfers. UGGT1/2 compete for that same fraction and share
ENTPD5 recycling. The caller owns the UDP-Glc debit and UMP return,
and must not add a second repeat charge. Rates and fractions are
replaceable effective assumptions, not measured HeLa constants.
"""

from dataclasses import dataclass

import numpy as np

from . import er_redox


GENES = (
    ("CANX", "P27824"), ("CALR", "P27797"), ("PDIA3", "P30101"),
    ("UGGT1", "Q9NYU2"), ("UGGT2", "Q9NYU1"), ("ENTPD5", "O75356"),
)

def _binding_fraction(sites, cargo):
    """Free/(Kd+free), with total bound never exceeding the site pool."""
    if sites <= 0.:
        return 0.
    kd = .9  # U, borrowed effective CANX/CALR capture scale
    lo, hi = 0., sites
    amount = float(np.sum(cargo))
    for _ in range(36):
        free = .5 * (lo + hi)
        if free + amount * free / (kd + free) > sites:
            hi = free
        else:
            lo = free
    free = .5 * (lo + hi)
    return free / (kd + free)


@dataclass(frozen=True)
class LectinFlux:
    multiplier: np.ndarray
    delivered_u_h: np.ndarray
    readouts: dict


@dataclass(frozen=True)
class Lectin:
    turnover_h: float = 6.
    pdia3_turnover_h: float = 6.

    def program(self, genes, reference_u, reference_request_u_h, clients):
        return Program(self, genes, reference_u, reference_request_u_h, clients)


class Program:
    def __init__(self, config, genes, reference_u, reference_request_u_h, clients):
        self.config = config
        self.genes = tuple(genes)
        reference = np.maximum(0., np.asarray(reference_request_u_h, dtype=float))
        if reference.shape != (len(self.genes),) or len(set(self.genes)) != len(self.genes):
            raise ValueError("Use one request per distinct delivery client")
        rows = {row.gene: row for row in clients if row.lectin_route}
        self.selected = np.array([g in rows for g in self.genes], dtype=bool)
        self.rows = tuple(rows.get(g) for g in self.genes)
        self.pdia = np.array([g in er_redox.clients() and g in rows for g in self.genes], dtype=bool)
        # A bypass competes with release at the sentinel monoglucose
        # window. The donor bypass is per T, with 1/T release.
        self.bypass = np.array([
            row.lectin_bypass / (1. + row.lectin_bypass) if row else 1. for row in self.rows
        ])
        sites = sum(max(0., reference_u[g]) for g in ("CANX", "CALR"))
        self.reference_binding = _binding_fraction(
            sites, reference * self.selected / config.turnover_h,
        )

    def flux(self, request_u_h, *, active_u, glycan_fraction=1.):
        """Return grants in the delivery roster order.

        glycan_fraction is the fraction with a sentinel glycan, from the
        shared OST transfer probability. It can be scalar or aligned with
        genes. Unglycosylated and bypassed clients remain in the same
        caller-owned delivery wait. No transfer is charged here.
        """
        request = np.maximum(0., np.asarray(request_u_h, dtype=float))
        if request.shape != self.selected.shape:
            raise ValueError("Use the compiled lectin client order")
        fraction = np.clip(glycan_fraction, 0., 1.)
        offered = request * self.selected * fraction
        needs = offered * (1. - self.bypass)
        sites = sum(max(0., active_u[g]) for g in ("CANX", "CALR"))
        binding = _binding_fraction(sites, needs / self.config.turnover_h)
        relative = min(1., binding / max(self.reference_binding, 1e-30))
        passes = needs * relative
        total = float(passes.sum())
        ceiling = sites * self.config.turnover_h
        if total > ceiling:
            passes *= ceiling / total
        # PDIA3 is a retained catalyst. Its single shared site pool
        # serves the disulfide-associated subset after lectin capture.
        pdi_demand = float(passes[self.pdia].sum())
        pdi_cap = max(0., active_u["PDIA3"]) * self.config.pdia3_turnover_h
        if pdi_demand > pdi_cap:
            passes[self.pdia] *= pdi_cap / pdi_demand
        delivered = request - needs + passes
        multiplier = np.divide(delivered, request, out=np.ones_like(request), where=request > 0.)
        return LectinFlux(multiplier, delivered, {
            "lectin_clients": float(self.selected.sum()),
            "lectin_sites_u": sites,
            "lectin_free_binding_fraction": binding,
            "lectin_requested_u_h": float(needs.sum()),
            "lectin_granted_u_h": float(passes.sum()),
            "lectin_pdia3_requested_u_h": pdi_demand,
            "lectin_pdia3_capacity_u_h": pdi_cap,
        })


@dataclass(frozen=True)
class Reglucosylation:
    total_u_h: float
    by_uggt_u_h: np.ndarray


def reglucosylate(marked_u_h, binding, triage, active_u, udp_glc_u, *, repeat_fraction=.10,
                  uggt_turnover_h=90., entpd5_turnover_h=120.):
    """Allocate one repeat per eligible marked client, with shared enzymes.

    marked_u_h follows er_glycans.clients in its *selected* order. The
    caller deducts total_u_h UDP-Glc and returns the same UMP once.
    """
    marked = np.maximum(0., np.asarray(marked_u_h, dtype=float))
    a = max(0., active_u["UGGT1"])
    b = max(0., active_u["UGGT2"])
    weights = binding * np.array([a, b])[:, None]
    eligible = weights[0] + weights[1]
    # Equivalently divide the shared eligible offer by the total
    # binding weight. This form also handles zero available sites.
    demand = weights @ (repeat_fraction * marked * triage / (.1 + eligible))
    capacity = np.array([a, b]) * uggt_turnover_h
    granted = np.minimum(demand, capacity)
    entpd5 = max(0., active_u["ENTPD5"]) * entpd5_turnover_h
    donor = max(0., udp_glc_u) / (max(0., udp_glc_u) + 10.)
    total = float(granted.sum())
    if total > entpd5:
        granted *= entpd5 / total
    granted *= donor
    return Reglucosylation(float(granted.sum()), granted)
