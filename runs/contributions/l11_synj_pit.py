"""At fixed SYNJ1 compare IP3 clearance and DNM1 access with added
endophilin. Count one EPN3, clathrin, tether lipid, endophilin pair
and SYNJ1 per occupied complex. Each additional hydrolyzed lipid adds
one PI4P and one phosphate. The EPN3 anchor remains protected.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_synj1 import active
from runs.contributions.l11_sh3gl3 import occupied
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndophilinPhosphatase(Component):
    source = (
        "R-HSA-8868651 PMID 22099461 endophilin and SYNJ1-145 "
        "recruitment before scission. Assume one available site on "
        "a mixed SH3GL1/3 pair. Select the shared peripheral SYNJ1 "
        "cohort, protected while engaged. Assume selective access "
        "to neighboring membrane over soluble IP3, and release before "
        "DNM1 action. Borrow EPN3 unit recruitment, 2 T residence, "
        "SYNJ1 1 U lipid midpoint and 1/T turnover. Share free enzyme "
        "above two pools/T. Buffer water and magnesium."
    )
    free: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * free * pit, per_cycle=[move(1, pit, bound), spend(1, free)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, pit), form(1, free)])
    local = cycle(rate=activity * bound * substrate / (1 * U + substrate),
                  per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


bound = cell.stock(cytosol, "synj1_endophilin_epn3_pit", U)
parts: tuple[Component, ...] = (
    EndophilinPhosphatase(free=active, pit=occupied, bound=bound,
                         substrate=pip2, product=pm_pi4p, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
