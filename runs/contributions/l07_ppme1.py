"""Allow PME-1 to reach methylated PP2A before B55 dissociates.

Q9Y570 RHEA:48548. doi:10.7554/eLife.79736 Fig 1, reconstituted
holoenzymes, supports direct holoenzyme demethylation. Represent the
Bα alternative in the existing methyl-sensitive B55 cohort. Preserve
the distinct free A/C reaction in l09_lcmt1. Keep the demethylated
trimer together until subsequent disassembly. Assume metal reloading
and core reactivation before return to l09_b56a. Water is buffered.

Compare matched LCMT1 supply with and without this route. Add the
demethylated intermediate to both A/C and B55 totals. Methanol is
released upon hydrolysis, before free B55 and core can be recovered.
The returned core is available for B56 or renewed methylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_lcmt1 as pp
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class HoloenzymeEditing(Component):
    source = (
        "eLife 79736. Borrow free-core 0.3/(U T) hydrolysis in the "
        "dilute limit. Assume mean recovery in 1 T, twice as fast as "
        "the illustrative spontaneous release of methylated core."
    )
    esterase: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    edited: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    hydrolysis = parameter(0.3 / (U * T), nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    erase = cycle(rate=hydrolysis * esterase * holo,
                  per_cycle=[move(1, holo, edited), form(1, alcohol)], publish_extent=True)
    release = cycle(rate=recovery * edited,
                    per_cycle=[spend(1, edited), form(1, regulator), form(1, core)], publish_extent=True)


edited = cell.stock(nucleus, "demethylated_b55_pp2a", U)
start: dict[Stock, Quantity] = {edited: 0 * U}
parts: tuple[Component, ...] = (
    Access(pool=pp.holo).named("methyl_b55_access"),
    HoloenzymeEditing(esterase=pp.pme1, holo=pp.holo, edited=edited, alcohol=pp.alcohol,
                      regulator=pp.b55, core=pp.core),
)
