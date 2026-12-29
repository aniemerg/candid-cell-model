"""P78325. PMID 25336660, human cell data on glycosylation,
proenzyme multimerization and autocatalytic processing. Apply to
a correctly glycosylated cohort in the l09_adam8 matrix scenario.
Select dimers as minimal processing units. Place activation late in
secretory transit as an assumption, without committing to a precise
organelle for cleavage. Count mature enzyme as active chain units.

Replace a preactivated pulse with ER precursor and compare fibronectin
capture and TGM2 substrate availability. Each dimer holds two chains.
Release one prodomain equivalent per chain. Include coat-bound cargo
in shared COPII totals and free and FN-bound mature chains in ADAM8
balance before surface retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_adam8 import active
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Autoprocessing(Component):
    source = (
        "Assume unit encounters with identical pair symmetry and a "
        "1 T processing delay, comparable to the COPII transit time. "
        "Buffer water and zinc. No secondary shedding in this pulse."
    )
    single: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    join = cycle(rate=association * single * single / 2,
                 per_cycle=[spend(2, single), form(1, pair)])
    mature = cycle(rate=cleavage * pair,
                   per_cycle=[spend(1, pair), form(2, processed), form(2, fragments)],
                   publish_extent=True)


er, loaded, transit, single, pair, processed, fragments = states = tuple(
    cell.stock(cytosol, "adam8_" + stage, U) for stage in (
        "er_precursor", "copii", "outbound", "late_precursor",
        "proenzyme_pair", "processed_secretory", "prodomains",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=single).named("adam8_er_exit"),
    Autoprocessing(single=single, pair=pair, processed=processed, fragments=fragments),
    SurfaceDelivery(arrived=processed, exposed=active).named("adam8_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
