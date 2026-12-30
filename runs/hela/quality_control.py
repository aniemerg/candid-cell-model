"""Homomer exposure modifies the existing protein turnover hazard.

McShane et al., Cell 167 (2016), doi:10.1016/j.cell.2016.09.015, used
metabolic pulse-chase to measure early stabilization. Figure 5A classifies
37 of 482 annotated mouse 3T3 homomer subunits as non-exponential, compared
with 142 of 934 heteromer subunits. In human RPE-1 cells 9.4% of the 3,133
filtered proteins were classified as non-exponential (Fig. 6A). Yanagitani
et al., Science 357 (2017), doi:10.1126/science.aan0178, demonstrated that
exposed interfaces on unassembled globin and ribosomal chains can promote
ubiquitination. These experiments motivate an exposure-dependent hazard.
The bulk HeLa turnover data used here do not identify a separate young
population or protein-specific hazards for each assembly form.
"""

import numpy as np


# Dimensionless sensitivity assumption for supported HeLa homomers.
# A 1.5-fold exposed/protected contrast yields at most a 5% cohort hazard
# change for a 10-percentage-point shift from reference exposure. The
# mammalian pulse-chase fractions above describe prevalence, not this ratio.
ORPHAN_BIAS = 0.5


class HomomerQualityControl:
    """Reference-normalized effective hazard from a live Delivery partition.

    Let f be exposed chains / total chains and b be orphan_bias. The
    multiplier (1 + b*f)/(1 + b*f_ref) preserves the reference bulk hazard.
    This rapid-exchange approximation applies the same realized intrinsic
    hazard (1/h) to each form. Multiply the requested intrinsic hazard once
    before shared proteasome service. Pass the resulting realized hazard to
    the existing total-chain loss and Delivery.flux(intrinsic=...).
    Delivery then applies it to each immature chain and each partial or
    final particle. One retired n-mer removes n chains. Free chains follow
    from the remaining total. Growth dilution is independent of exposure.

    An explicitly form-specific implementation would use k/(1+b*f_ref)
    for immature and final forms and (1+b)*k/(1+b*f_ref) for free and partial
    forms, with k the reference intrinsic hazard. Its total-chain loss is
    the sum of these form losses in chain equivalents, after any capacity
    limits. That convention replaces the uniform hazard on substocks.
    """

    def __init__(self, delivery, *, cohort_count, orphan_bias=ORPHAN_BIAS):
        if not np.isfinite(orphan_bias) or orphan_bias < 0.0:
            raise ValueError("orphan_bias must be finite and nonnegative")
        self.homomers = delivery.homomers
        self.indices = delivery.indices[self.homomers]
        self.cohort_count = cohort_count
        self.orphan_bias = orphan_bias
        reference = delivery.partition(delivery.start, delivery.totals)
        self.reference_fraction = self.exposed_fraction(reference)
        self._reference_weight = 1.0 + orphan_bias * self.reference_fraction

    def exposed_fraction(self, partition):
        """Return exposed fractions in Delivery.homomers order."""
        rows = self.homomers
        # Competent is final particles times their stoichiometry, in chain
        # U. Bound is the sum over all particle stoichiometries, also chain U.
        final = partition.competent[rows]
        partial = np.maximum(0.0, partition.bound[rows] - final)
        exposed = np.maximum(0.0, partition.free[rows]) + partial
        total = exposed + final + np.maximum(0.0, partition.immature[rows])
        return np.divide(exposed, total, out=np.zeros_like(total), where=total > 0.0)

    def multiplier(self, partition):
        """Return one multiplier per Program cohort, including nonclients."""
        scale = np.ones(self.cohort_count)
        if self.orphan_bias > 0.0 and self.indices.size:
            weight = 1.0 + self.orphan_bias * self.exposed_fraction(partition)
            scale[self.indices] = weight / self._reference_weight
        return scale
