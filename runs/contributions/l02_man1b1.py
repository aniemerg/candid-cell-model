"""A selected Golgi quality-control pulse can return to ER lectins.

R03 Q9UKM7 row 751629 (IDA). PMC3623633 supports gamma-COP interaction
and retrieval of escaped glycoproteins. PMID 34698634 locates MAN1B1 in
Golgi and assigns routine ER M9 trimming to EDEM2. Test a distinct cohort
that reaches Golgi at M9 and returns after conversion to M8B. Selection
by this glycan alone is hypothetical. Index segregated luminal pools at
the cytosolic membrane boundary following l11_copi and l02_ost.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l02_os9, l02_ost, l11_arf1, l11_copi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MannoseCut(Component):
    source = (
        "PMID 10521544 and PMID 34698634. Represent one hydrolysis per stage "
        "with excess water. After retrograde transport, borrow shared EDEM "
        "capacity for the M8B to M7A branch only. Omit other isomers. "
        "Use l02_ost illustrative low-load 1/T hazard at 1 U enzyme."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    mannose: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, product), form(1, mannose)],
        publish_extent=True,
    )


class CoatAccess(Component):
    source = "Share free COPI between cohorts at up to its assumed uncoating rate."
    free: Stock = reads_amount(U)
    ceiling = parameter(1.6 / T, nonnegative=True)
    allocation = share(free, capacity=ceiling * free, grant=proportional)


man1b1 = cell.stock(cytosol, "golgi_active_man1b1", U)
m9 = cell.stock(cytosol, "golgi_m9_quality_control", U)
m8 = cell.stock(cytosol, "golgi_m8b_quality_control", U)
golgi_sugar = cell.stock(cytosol, "golgi_released_mannose", U)
loaded = cell.stock(cytosol, "copi_m8b_loaded", U)
inbound = cell.stock(cytosol, "er_bound_m8b", U)
returned = cell.stock(cytosol, "er_returned_m8b", U)
er_sugar = cell.stock(cytosol, "er_released_mannose", U)
first = MannoseCut(enzyme=man1b1, substrate=m9, product=m8, mannose=golgi_sugar).named("golgi_m9_cut")
alternative_access = CoatAccess(free=l11_copi.free)  # l11_copi owns the live budget.
retrieval = l11_copi.CopiRetrieval(
    arf=l11_arf1.active, donor=m8, free=l11_copi.free, coated=loaded,
    inbound=inbound, destination=returned,
).named("copi_m8b")
second = MannoseCut(enzyme=l02_ost.edem, substrate=returned, product=l02_os9.client,
                    mannose=er_sugar).named("er_m8b_cut")
supply = synthesis(man1b1, 0.1 * U / T, source="Effective Golgi delivery balancing loss at 1 U.")
loss = degradation(man1b1, 0.1 / T, source="Assumed mean lifetime 10 T, longer than transit.")
parts: tuple[Component, ...] = (first, retrieval, second, supply, loss)
# Supply 1 U M9 and set retrieval.recognition to 0.5/(U*U*T) as in l11_copi
# to compare OS9 delivery with or without first-cut activity. Baseline has
# no pulse and recognition off. Include loaded in the COPI capacity balance.
start: dict[Stock, Quantity] = {
    man1b1: 1 * U, m9: 0 * U, m8: 0 * U, golgi_sugar: 0 * U, loaded: 0 * U,
    inbound: 0 * U, returned: 0 * U, er_sugar: 0 * U,
}
