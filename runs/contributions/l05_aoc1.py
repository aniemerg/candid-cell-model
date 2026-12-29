"""MAR04423 RHEA:18274. Human diamine oxidase P19801 PMID
12072962 supports putrescine as an alternative substrate. Model
a conditional extracellular copper-loaded cohort without histamine.
Assume dilute 0.25/(U² T) activity on the LOXL2 comparison scale.
Compete with uptake before spermidine synthesis. Return one nitrogen
to external ammonium and one to the aldehyde pool including cyclic
forms. No matrix entry assumed. One peroxide enters the PXDN pool.
Water and protons buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l11_putrescine import outside
from runs.contributions.l06_loxl2 import oxygen, px, ammonium


class ExternalDiamineOxidation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=activity * active * outside * oxygen,
                    per_cycle=[spend(1, outside), spend(1, oxygen), form(1, aldehyde),
                               form(1, ammonium), form(1, peroxide)], publish_extent=True)


active = cell.stock(cytosol, "outside_active_aoc1", U)
aldehyde = cell.stock(cytosol, "4_aminobutanal_outside", U)
reaction = ExternalDiamineOxidation(
    active=active,
    aldehyde=aldehyde,
    outside=outside,
    oxygen=oxygen,
    ammonium=ammonium,
    peroxide=px.peroxide,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    aldehyde: 0 * U,
}
