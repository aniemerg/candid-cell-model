"""PMC9512404. Human mPSF has two FIP1 copies but either can recruit
the single PAP. CPX-2698. Select the fully occupied cohort
for downstream docking. This does not imply that partial particles
cannot bind PAP or recognize a signal. Initial assembled particles
carry two copies. Exchange only before CPSF160-WDR33 docking.

At fixed free CPSF30 and scaffold pulse vary FIP1 availability for
completed CPSF and downstream FOS processing. Include two FIP1
per fully loaded CPSF30 in all assembled or substrate-bound states.
Keep subunit totals closed as for the scaffold.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_cpsf4 import cpsf30
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class FirstFipSite(Component):
    source = (
        "Assume equivalent sites at 1/(U T) each and a 10 T residence "
        "matching recognition assembly. Exchange on undocked CPSF30."
    )
    free: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    occupy = cycle(rate=2 * binding * free * factor,
                   per_cycle=[move(1, free, loaded), spend(1, factor)], publish_extent=True)
    empty = cycle(rate=release * loaded,
                  per_cycle=[move(1, loaded, free), form(1, factor)])

    # One remaining site and two equivalent dissociation routes.
    fill = cycle(rate=binding * loaded * factor,
                 per_cycle=[move(1, loaded, double), spend(1, factor)], publish_extent=True)
    partial = cycle(rate=2 * release * double,
                    per_cycle=[move(1, double, loaded), form(1, factor)])


single = cell.stock(nucleus, "cpsf30_single_fip1", U)
free = cell.stock(nucleus, "unoccupied_cpsf30", U)
factor = cell.stock(nucleus, "free_fip1l1", U)
parts: tuple[Component, ...] = (
    Access(pool=cpsf30).named("fip1_cpsf30_access"),
    Access(pool=single).named("single_fip1_access"),
    Access(pool=factor).named("free_fip1_access"),
    FirstFipSite(free=free, factor=factor, loaded=single, double=cpsf30),
)
start: dict[Stock, Quantity] = {single: 0 * U, free: 0 * U, factor: 0 * U}

