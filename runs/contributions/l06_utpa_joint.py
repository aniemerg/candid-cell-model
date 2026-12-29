"""Replace a subset of l06_nol11.partial with scaffolds missing WDR75.
Count WDR75 from its first incorporation through NOL11 recruitment,
47S capture and recycled processomes. The U3/FBL route supplies the
guide. No extra rRNA or preassembled processomes are created.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l06_nol11 import partial
from runs.contributions.l06_wdr75 import free
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class EarlyUTPA(Component):
    source = (
        "PMID 22916032 human nucleolar t-UTP associates NOL11 with "
        "WDR75. Resolve one of each per assembly set, with WDR75 first "
        "as an illustrative order only. Borrow 4/(U T) WDR75 capture "
        "from l06_wdr75. No independent binary dimer implied."
    )
    partner: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    assembly = parameter(4 / (U * T), nonnegative=True)
    complete = cycle(rate=assembly * partner * core,
                     per_cycle=[move(1, core, product), spend(1, partner)], publish_extent=True)


core = cell.stock(nucleus, "ssu_sets_lacking_wdr75_nol11_fbl", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("wdr75_access"),
    synthesis(free, 0 * U / T, source="Optional additional nuclear WDR75 arrival."),
    degradation(free, 0.1 / T, source="Borrow NOL11 loss for unassembled WDR75 only."),
    EarlyUTPA(partner=free, core=core, product=partial),
)
start: dict[Stock, Quantity] = {core: 0 * U}
