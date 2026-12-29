"""Q08043 and PMC3784532. In a fast muscle context compare equal
total peripheral alpha-actinin dimers with different ACTN2:ACTN3
ratios. Calsarcin-2 (MYOZ1) binds ACTN2 more strongly than ACTN3.
Model competition with calcineurin for MYOZ1 and read free PPP3CA
and MYOZ3 recruitment. Count one MYOZ1 per complex and one dimer
or one catalytic subunit respectively. No compensation inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_myoz3 import calcineurin
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_actn2 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalsarcinBinding(BAF45Binding):
    source = (
        "One competing contact per MYOZ1. Restrict to unoccupied "
        "dimers. Borrow MYOZ3 1/(U T) capture and 0.5/T release. "
        "Use 0.25/T ACTN2 release as a synthetic affinity ordering, "
        "not a fitted ratio. Ignore mixed dimers."
    )


three, scaffold, two_bound, three_bound, inhibited = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "peripheral_actn3_dimer", "free_myoz1", "myoz1_actn2", "myoz1_actn3", "myoz1_ppp3ca",
    )
)
parts: tuple[Component, ...] = (
    CalsarcinBinding(scaffold=scaffold, partner=dimer, assembled=two_bound,
                     release=0.25 / T).named("myoz1_actn2_bind"),
    CalsarcinBinding(scaffold=scaffold, partner=three, assembled=three_bound).named("myoz1_actn3_bind"),
    CalsarcinBinding(scaffold=scaffold, partner=calcineurin, assembled=inhibited).named("myoz1_ppp3ca_bind"),
    Access(pool=dimer).named("actn2_free_access"),
    Access(pool=three).named("actn3_free_access"),
    Access(pool=scaffold).named("myoz1_free_access"),
    synthesis(three, 0 * U / T, source="Conditional fast muscle dimer input."),
    degradation(three, 0.02 / T, source="Assume 50 T free dimer lifetime."),
    synthesis(scaffold, 0 * U / T, source="Optional MYOZ1 pulse."),
    degradation(scaffold, 0.1 / T, source="Borrow free MYOZ3 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
