"""PMID 21775625, epithelial p120 interaction and E-cadherin entry.
Vary p72 NUMB at matched p120 and Golgi delivery. Compare CTNNA1
loading and JAM4 uptake. Count one intact CDH1:CTNNB1:p120 per pit
and vesicle, and one NUMB per pit until internalization. Restrict
sites to the p120-positive cohort as in l01_p120.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_p120 import sites
from runs.contributions.l09_lnx1 import numb
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinEntry(Component):
    source = (
        "Assume p72 is competent under permissive aPKC conditions. "
        "Borrow unit-input JAM4 1 T capture, assume 1 T to uncoating "
        "with ample AP2 and Eps15. Keep both catenins on cargo during "
        "this short pulse. Group internal vesicles with cytosolic JAM4."
    )
    adaptor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    vesicle: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * adaptor * surface,
                 per_cycle=[move(1, surface, pit), spend(1, adaptor)])
    enter = cycle(rate=uptake * pit,
                  per_cycle=[move(1, pit, vesicle), form(1, adaptor)], publish_extent=True)


pit = cell.stock(cytosol, "numb_p120_cdh1_ctnnb1_pit", U)
vesicle = cell.stock(cytosol, "internal_p120_cdh1_ctnnb1", U)
parts: tuple[Component, ...] = (
    Access(pool=numb).named("numb_p72_access"),
    CadherinEntry(adaptor=numb, surface=sites, pit=pit, vesicle=vesicle).named("numb_cadherinentry"),
)
start: dict[Stock, Quantity] = {pit: 0 * U, vesicle: 0 * U}
