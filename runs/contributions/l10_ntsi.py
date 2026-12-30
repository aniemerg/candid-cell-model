"""MAR03989 already has MGAM. Include the parallel human SI N site.
At matched surface SI and maltose input vary luminal isomaltose.
Follow MGAM's share of maltose hydrolysis and glucose delivery to
SGLT1. Both disaccharides count twice in the hexose balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_mgam import chains
from runs.contributions.l10_si import surface, glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntestinalIsomaltase(Component):
    source = (
        "PMID 20356844 via CatLog. Human ntSI pH 6.5, 37 C maltose "
        "and isomaltose Km 7.1 and 11.1 mM at assumed 1 mM/U. "
        "Scale kcat 137 and 97 s^-1 against ntMGAM maltose 111 s^-1 "
        "assigned 1/T. Assume competitive access independent of the "
        "C site, buffered water, negligible early product inhibition."
    )
    enzyme: Stock = reads_amount(U)
    maltose: Stock = reads_amount(U)
    isomaltose: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    km = parameter(7.1 * U, within=(0.001, 1000))
    ki = parameter(11.1 * U, within=(0.001, 1000))
    linear = parameter((137 / 111) / T, nonnegative=True)
    branched = parameter((97 / 111) / T, nonnegative=True)
    _available = enzyme / (1 + maltose / km + isomaltose / ki)
    split14 = cycle(rate=linear * _available * maltose / km,
                    per_cycle=[spend(1, maltose), form(2, product)], publish_extent=True)
    split16 = cycle(rate=branched * _available * isomaltose / ki,
                    per_cycle=[spend(1, isomaltose), form(2, product)], publish_extent=True)


iso = cell.stock(cytosol, "isomaltose_outside", U)
parts: tuple[Component, ...] = (
    IntestinalIsomaltase(enzyme=surface, maltose=chains["s2"], isomaltose=iso, product=glucose),
)
start: dict[Stock, Quantity] = {iso: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=iso).named("bl_l10_ntsi_iso_access"),
)
