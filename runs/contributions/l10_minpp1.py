"""R-HSA-1855225. Compare ER glucose-6-phosphate exchange from
matched luminal IP6 inputs with and without MINPP1. Track one ring
and six phosphates across substrate, Ins(1,2,4,5,6)P5 and released
Pi including export. No transfer from cytosolic IPPK inferred.
Do not merge product with the existing Ins(1,3,4,5,6)P5 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_minpp1 import minpp1, pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalPhytate(Component):
    source = (
        "Q9UNW1 Reactome R-HSA-1855225 and doi:10.1038/s41467-020-19919-y "
        "support initial 3-phosphate removal. Buffered water. Borrow "
        "l06_minpp1 dilute IP5 coefficient 1/(U T) for small combined "
        "loads. Retain its turnover. Human hepatocyte half-lives 42.525 "
        "and 37.299 h (PMID 29449567) lack a conversion to T."
    )
    enzyme: Stock = reads_amount(U)
    phytate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=activity * enzyme * phytate,
                    per_cycle=[move(1, phytate, product), form(1, phosphate)], publish_extent=True)


ip6 = cell.stock(cytosol, "er_ins_p6", U)
ip5 = cell.stock(cytosol, "er_ins_12456_p5", U)
parts: tuple[Component, ...] = (
    LuminalPhytate(enzyme=minpp1, phytate=ip6, product=ip5, phosphate=pi),
)
start: dict[Stock, Quantity] = {ip6: 0 * U, ip5: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=ip6).named("bl_l10_minpp1_ip6_access"),
)
