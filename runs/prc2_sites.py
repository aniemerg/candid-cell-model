"""Independent SC01 teaching example, including R03-C-019-CPX-2329.

Complex Portal CPX-2320 and CPX-2329 annotate H3K27 methylation for the
two variants (ECO:0005547, inferred). Neither establishes simultaneous
activity on one pool, relative rates here, or how access should be split.
All rates and the shared two-state representation are hypothetical.
"""

from cellmodel import Component, Stock, T, U, parameter, proportional, reads_amount, share
from runs.h3k27 import H3K27Marking


class VariantMarking(H3K27Marking):
    """Name each instance separately to retain its own activity and flow total."""

    source = (
        "Complex Portal CPX-2320 (EZH1) or CPX-2329 (EZH2), according to catalyst. "
        "The illustrative flow pools all degrees of H3K27 methylation."
    )


class SiteAccess(Component):
    """Limit the combined flow out of the integrator's unmarked stock."""

    source = "Assumed access per remaining site, shared in proportion to requested rates."
    unmarked: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    sharing = share(unmarked, capacity=ceiling * unmarked, grant=proportional)
