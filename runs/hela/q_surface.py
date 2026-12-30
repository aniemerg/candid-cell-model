"""Transient availability of the shared q/Q carrier in an exposed cell.

Burtnyak et al., doi:10.1073/pnas.2425364122, expression of labeled
SLC35F2 shows membrane and Golgi localization. Table / Fig 4 affinities
are apparent transport constants in HeLa. No imaging here demonstrates
ligand-induced redistribution. This is an explicit, falsifiable transfer
hypothesis for the discrepancy between rapid initial uptake and late
gel and mass-spectrometry measurements.

Keep total protein and its existing homeostasis. Add one redistribution
from the accessible surface population to its existing complement. The
normal delivery term can return it to the surface. The residual q route
and the metabolic fates of q or Q are independent of this redistribution.
"""

from dataclasses import dataclass, replace
from math import isfinite

from .queuine import K_TRANSPORT_NM, K_NUCLEOSIDE_NM


@dataclass(frozen=True)
class Redistribution:
    # Approximate saturation-dependent extra internalization rate in h^-1.
    # At balanced growth the relaxation rate for the existing accessible
    # fraction is k0 = delivery + endocytosis + intrinsic loss + growth
    # ≈ 0.29244 h^-1. Decrease 1.75x activity to 0.3x at full occupancy
    # using k0*(1.75/0.3 - 1). Those are empirical delivery scenarios,
    # not measurements of surface activity. No extra protein loss occurs.
    per_h: float = 1.4134577429684965

    def __post_init__(self):
        if not isfinite(self.per_h) or self.per_h < 0:
            raise ValueError("Specify a nonnegative redistribution rate")

    def internalize(self, surface_u, medium, ml):
        # Apparent competitive occupancy is the fractional loading of
        # the shared carrier. Use actual extracellular q/Q in nM.
        burden = (max(0.0, medium[0]) / K_TRANSPORT_NM + max(0.0, medium[1]) / K_NUCLEOSIDE_NM) / ml
        return self.per_h * max(0.0, surface_u) * burden / (1.0 + burden)


OPTIONS = ("constant", "fast", "base_fast", "traffic", "weaker", "stronger", "feedback", "slow")


def apply(cfg, name):
    """Keep all well settings and all non-carrier kinetic terms unchanged."""
    if name not in OPTIONS:
        raise ValueError(name)
    if name == "constant":
        return cfg
    speed = 0.3 if name == "slow" else 1.75
    k = cfg.kinetics
    # A speed adjustment changes the surface carrier, leaving the
    # unrelated low-affinity base flux at the reference capacity.
    rates = replace(
        k, capacity_scale=k.capacity_scale * speed, residual_scale=k.residual_scale / speed
    )
    if name == "base_fast":
        # Apparent maximal capacities for q and Q came from separate KO
        # preparations in Burtnyak Fig 4. Changing turnover for q alone
        # leaves k.capacity_scale * k.Q_over_q invariant. Surface chains
        # and competition between the two molecular forms are unchanged.
        rates = replace(rates, Q_over_q=k.Q_over_q / speed)
    if name == "feedback":
        # Previously implemented intracellular q+Q attenuation, assumed
        # half-response of 1 µM. This leaves the surface count unchanged.
        rates = replace(rates, feedback_inv_uM=1.0)
    factor = {"traffic": 1.0, "weaker": 0.5, "stronger": 2.0}.get(name, 0.0)
    traffic = Redistribution(Redistribution().per_h * factor) if factor else None
    return replace(cfg, kinetics=rates, q_redistribution=traffic)
