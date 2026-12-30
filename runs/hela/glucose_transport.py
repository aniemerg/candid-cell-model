"""One reversible glucose carrier pool at the plasma membrane.

Marín-Hernández et al., FEBS J (2014), doi:10.1111/febs.12864,
Table 1. After 24 h conditioning in initially 25 mM glucose with
medium renewal at 12 h, HeLa total GLUT apparent K = 7 ± 1 mM
(n=3 batches), Vmax = 23 ± 10 nmol/min/mg cellular protein (n=5).
The standard deviations describe separate measurements. Table 1 gives
23 and the model discussion uses 24. We use the table. At 5 mM these
were 8 ± 2 and 28 ± 17. Use the *same* 25 mM law across all doses.
The 2.5 mM group changed apparent affinity. There is no measured time
course here for translocation or isoform exchange.

Approximate the total by the tracked surface SLC2A1 pool. GLUT3 is not
separately resolved. Use a common binding denominator and unit equilibrium
ratio. The reverse K = 10 mM is borrowed from that paper's model.
This changes only membrane flux. The prestimulus cytosolic glucose level,
glycolytic enzyme capacities, ATP demand and reference net utilization
are left at their earlier estimates. Those quantities need not be at
steady state under a transferred absolute uptake capacity.
"""

from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True)
class Carrier:
    outside_mM: float = 7.0
    inside_mM: float = 10.0
    # nmol/min/mg. None means keep the original net flux at the
    # reference substrate amounts. Never refit for the current medium.
    capacity: float | None = 23.0
    protein_pg: float = 250.0  # assumed for the activity-to-copy conversion

    def __post_init__(self):
        for x in (self.outside_mM, self.inside_mM, self.protein_pg, self.capacity):
            if x is not None and (not isfinite(x) or x <= 0.0):
                raise ValueError("Use finite positive concentrations and capacity")

    def vmax(self, model):
        """fmol/(cell s) at the reference surface count, both routes."""
        if self.capacity is not None:
            # 1 mg = 1e9 pg, 1 nmol = 1e6 fmol, 60 seconds/min.
            return self.capacity * self.protein_pg / 60000.0
        p = model.parameters
        a, b = p.glucose_reference_mM, p.cyt_glucose_reference_mM
        if a <= b:
            raise ValueError("Positive reference uptake requires a downhill glucose gradient")
        return (
            model.glucose_flux_ref
            * (self.outside_mM + a + b * self.outside_mM / self.inside_mM)
            / (a - b)
        )

    def flux(self, model, state, bath_mM, active_copies):
        """One bidirectional law. Return two nonnegative terms in fmol/cell/s."""
        p = model.parameters
        inside = max(0.0, state.free_glucose) / (p.cell_pl * (1 - p.matrix_volume_fraction))
        scale = active_copies / model.carbon.glut1_reference
        # Haldane constraint gives a numerator proportional to Gout - Gin.
        # Equal concentrations cancel even for unequal half-saturations.
        common = (
            self.vmax(model)
            * scale
            / (self.outside_mM + bath_mM + inside * self.outside_mM / self.inside_mM)
        )
        return common * bath_mM, common * inside


# Kinetics of acute HeLa glucose transport in Rodríguez-Enríquez et al.
# doi:10.1002/jcp.21885, D-glucose, 37 °C. Separate culture estimate.
CASES = {
    "measured": Carrier(),
    "matched": Carrier(capacity=None),
    "earlier": Carrier(outside_mM=9.3, capacity=17.2),
    "normal": Carrier(outside_mM=8.0, capacity=28.0),
    "low": Carrier(capacity=13.0),
    "high": Carrier(capacity=33.0),
}


@dataclass(frozen=True)
class GrowthSupport:
    """A separate hypothesis about biosynthetic demand at moderate glucose.

    The existing net glucose utilization law stays intact. The maximum
    fraction of growth requested scales with the available surface carrier
    occupancy. This proxy makes no claim that GLUT1 signals directly.
    Nutrient stress and this limit act on the same request, so use the
    more restrictive fraction only. No extra uptake, enzyme or ATP debit.

    Marín-Hernández et al., doi:10.1111/febs.12864 Fig S1 and Results,
    separate HeLa series with daily feeds. Reported 'growth' at 5 mM
    fell 32% relative to 25 mM. For the middle scenario only, interpret
    that as a relative growth-rate difference at 5 vs 25 mM, ignoring
    depletion and arrest. The exact growth statistic is uncertain. This
    conditional estimate is not a measured elasticity. See Table 1 for K.
    """

    share: float
    half_mM: float = 7.0
    fed_mM: float = 25.0

    def __post_init__(self):
        if not 0.0 <= self.share <= 1.0 or not all(
            isfinite(x) and x > 0.0 for x in (self.half_mM, self.fed_mM)
        ):
            raise ValueError("Use a bounded growth share and positive glucose concentrations")

    def fraction(self, glucose_mM, relative_surface):
        occupied = glucose_mM / (glucose_mM + self.half_mM)
        reference = self.fed_mM / (self.fed_mM + self.half_mM)
        capacity = min(1.0, max(0.0, relative_surface) * occupied / reference)
        return 1.0 - self.share * (1.0 - capacity)


SUPPORT = {
    "partial": GrowthSupport(0.5),
    "growth": GrowthSupport(0.32 / (1.0 - (5.0 / 12.0) / (25.0 / 32.0))),
    "full": GrowthSupport(1.0),
}
