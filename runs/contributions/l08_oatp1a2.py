"""MAR06097. Choose OATP1A2 alone. Fujiwara et al., Identification
of thyroid hormone transporters in humans (2001), human OATP uptake
Km about 7 and 8 µM for T3 and T4. Borrow DIO1 1 µM/U. Omit obligatory
GSH and bicarbonate exchange because substrate-specific coupling
is unclear. PMID 17412826 also found no obligatory GSH for related
OATP1B3 in bile acid assays. Do not infer joint subunit assembly.

Compare DIO3 and UGT1A3 access at fixed MCT8 and changing T3 load.
Count the four iodines of each imported T4 in free or conjugated
hormone or deiodinated products plus iodide.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_mct8 import external3, external4, t3, t4
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HormoneUptake(Component):
    source = (
        "Assume an initial inward pulse with permissive anion "
        "gradients and competitive uptake. Borrow MCT8 1/T "
        "maximum turnover per carrier. Ignore other organic anions."
    )
    active: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    cyt3: Stock = reads_amount(U)
    cyt4: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _t3 = three / (7 * U)
    _t4 = four / (8 * U)
    _capacity = turnover * active / (1 + _t3 + _t4)
    take3 = flow(source=three, target=cyt3, rate=_capacity * _t3, publish_total=True)
    take4 = flow(source=four, target=cyt4, rate=_capacity * _t4, publish_total=True)


active = cell.stock(cytosol, "surface_slco1a2", U)
route = HormoneUptake(active=active, three=external3, four=external4, cyt3=t3, cyt4=t4)
parts: tuple[Component, ...] = (
    route, Access(pool=external3).named("external_free_t3_access"),
    synthesis(active, 0 * U / T, source="Optional surface OATP1A2 delivery."),
    degradation(active, 0.1 / T, source="Borrow MCT8 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
