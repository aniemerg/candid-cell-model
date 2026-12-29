"""Compare CTNNA1 release and actin capture at matched catenin supply.
A cis unit contains two completed tails in the same membrane. Count
two CDH1, CTNNA1 and CTNND1 and two of the chosen catenin per unit.
No contact across cells is counted by this step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cdh1_actin import docked
from runs.contributions.l06_cdh1_jup_p120 import junction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateralPair(Component):
    source = (
        "Reactome 99 R-HSA-9934411 PMIDs 9700170 and 25600236 "
        "cis clustering of CDH1. Approximate the smallest lateral "
        "cluster as a homogeneous pair with accessible calcium-loaded "
        "ectodomains. Omit larger arrays and mixed pairs. Borrow the "
        "0.3/(U T) CTNNA1 pairing and 0.3/T release scales, assuming "
        "cluster breakup before independent actin capture or tail loss."
    )
    mobile: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    pairing = parameter(0.3 / (U*T), nonnegative=True)
    release = parameter(0.3 / T, nonnegative=True)
    assemble = cycle(rate=pairing * mobile * mobile,
                     per_cycle=[spend(2, mobile), form(1, cluster)], publish_extent=True)
    disperse = cycle(rate=release * cluster, per_cycle=[spend(1, cluster), form(2, mobile)])


beta = cell.stock(cytosol, "cis_pair_cdh1_ctnnb1", U)
gamma = cell.stock(cytosol, "cis_pair_cdh1_jup", U)
parts: tuple[Component, ...] = (
    LateralPair(mobile=docked, cluster=beta).named("cdh1_cis_beta"),
    LateralPair(mobile=junction, cluster=gamma).named("cdh1_cis_gamma"),
)
start: dict[Stock, Quantity] = {beta: 0 * U, gamma: 0 * U}
