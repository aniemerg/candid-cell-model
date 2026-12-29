"""Q9BV94 PMID 32065582. Attach a conditional post-calnexin M9
cohort to mature EDEM2:TXNDC11. Select only a pulse with persistent
folding defects. Leave capture off for unclassified UGGT2 products.
The existing resident pulse remains separate. Return M8B to the
common UGGT1 and EDEM3 decision, without committing it to ERAD.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_erqc_return import product
from runs.contributions.l02_man1b1 import er_sugar, returned
from runs.contributions.l10_edem2 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PersistentClient(Component):
    source = (
        "Use a dimensionless accessible fraction for a persistent M9 "
        "pulse. Match resident 1/(U T) dilute trimming via equal "
        "release and hydrolysis at 1/T with doubled capture. Assume "
        "water in excess and no loss while bound."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    accessible = parameter(0, within=(0, 1))
    capture = parameter(2 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=accessible * capture * enzyme * client,
                 per_cycle=[move(1, client, held), spend(1, enzyme)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, client), form(1, enzyme)])
    cut = cycle(rate=activity * held,
                per_cycle=[move(1, held, trimmed), form(1, enzyme), form(1, sugar)], publish_extent=True)


held = cell.stock(cytosol, "er_edem2_txndc11_uggt2_m9", U)
route = PersistentClient(enzyme=active, client=product, held=held, trimmed=returned, sugar=er_sugar)
parts: tuple[Component, ...] = (
    Access(pool=active).named("edem2_access"), Access(pool=held).named("edem2_m9_access"), route,
)
# Compare accessible 0 vs 1 at fixed UGGT2 input and resident M9.
# Held contains nine mannoses and one EDEM2 complex. Each cut
# releases one mannose and makes one M8B available for the next cut.
start: dict[Stock, Quantity] = {held: 0 * U}
