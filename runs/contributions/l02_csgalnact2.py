"""R-HSA-1971482. Can growing chains compete with CS initiation?

Select CSGALNACT2 as the alternate enzyme on Golgi linkers, with
CSGALNACT1 still available. PMID 12446672 compares recombinant
activities on linker analogs and elongating acceptors. Use weaker
initiation as a sensitivity case. Do not interpret the inter-enzyme
comparison as an absolute specificity ratio or infer recognition of
any particular peptide core. Both transfers add beta1,4 GalNAc.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_chsy1 import acid_end, gal_end
from runs.contributions.l06_csgalnact1 import linker, primed, galnac, udp, golgi_stock
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis


class GalnacAllocation(Component):
    source = (
        "Assume equal 1 U half scales and 2/T turnover at unit donor "
        "for isolated elongation at saturation. Trial a fourfold "
        "lower initiation efficiency. Use the same PAPS-independent "
        "UDP-GalNAc debit as CSGALNACT1."
    )
    enzyme: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(2 / (U * T), nonnegative=True)
    relative = parameter(0.25, nonnegative=True)
    _factor = turnover * enzyme * sugar / (1 * U + linker + growing)
    start_chain = cycle(rate=relative * _factor * linker,
                        per_cycle=[move(1, linker, first), move(1, sugar, released)], publish_extent=True)
    add = cycle(rate=_factor * growing,
                per_cycle=[move(1, growing, extended), move(1, sugar, released)], publish_extent=True)


active = golgi_stock("active_csgalnact2")
parts: tuple[Component, ...] = (
    Access(pool=acid_end).named("cs_glca_end_access"),
    GalnacAllocation(enzyme=active, linker=linker, first=primed, growing=acid_end,
                     extended=gal_end, sugar=galnac, released=udp),
    synthesis(active, 0 * U / T, source="Optional Golgi CSGALNACT2 supply."),
    degradation(active, 0.1 / T, source="Borrow CSGALNACT1 10 T mean lifetime."),
)
# Compare HS commitment and CHSY3 transfer over acid_end inputs.
# Each transfer conserves core count, adds one residue and releases
# one UDP. Chain length must include both CSGALNACT2 extents.
start: dict[Stock, Quantity] = {active: 0 * U}
