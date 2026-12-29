"""R-HSA-1362416, PMID 11823441. Test reversible Fe(II) binding
of mature monomer apart from the optional ferric storage assembly.
PMC8924461 discusses uncertainty over iron donation. Do not transfer
metal directly to ISCU or change the NIAUFX catalytic stoichiometry.
Use a single effective site in the low occupancy limit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import iron
from runs.contributions.l03_mpp_fxn import mature
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class FerrousFrataxin(Component):
    source = (
        "Assume exchange precedes ISC docking. Borrow docking encounter "
        "scale from CompleteISC and assume a one T residence. Apparent "
        "Kd 1 U is illustrative given unknown accessible matrix volume."
    )
    free: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=bind * free * metal,
                 per_cycle=[move(1, free, occupied), spend(1, metal)], publish_extent=True)
    unload = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, free), form(1, metal)], publish_extent=True)


occupied = cell.stock(matrix, "monomeric_fxn_ferrous", U)
parts: tuple[Component, ...] = (
    FerrousFrataxin(free=mature, metal=iron, occupied=occupied),
    Access(pool=mature).named("mature_monomeric_fxn_access"),
    # Unloading here and donation to ferrochelatase in l03_fech_frataxin
    # both draw on the ferrous monomer.
    Access(pool=occupied).named("monomeric_fxn_ferrous_access"),
)
# Compare FECH and NIAUFX formation at matched MPP input. Include
# one Fe and one processed FXN per occupied monomer, no O2 debit.
start: dict[Stock, Quantity] = {occupied: 0 * U}
