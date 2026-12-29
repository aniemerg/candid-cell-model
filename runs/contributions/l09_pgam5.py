"""R-HSA-8948139, Chen et al. PMID 24746696. Use the curated
outer-membrane PGAM5-S pool with access to the receptor tail.
Compare Ser17-positive patches after equal Ser13 input with and
without PGAM5 activity. SRC competes for the same singly marked
substrate. No activity on the Tyr18 mark assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_mito_ulk1 import fundc1
from runs.contributions.l09_fundc1_s13 import ps13
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Ser13Hydrolysis(Component):
    source = (
        "Assume one active PGAM5-S site per unit and 1/T at unit "
        "phosphatase to match saturated CK2. Buffer water, release "
        "one inorganic phosphate into the cytosol per receptor."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    permissive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * enzyme * marked,
                   per_cycle=[move(1, marked, permissive), form(1, pi)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_outer_membrane_pgam5_s", U)
parts: tuple[Component, ...] = (
    Ser13Hydrolysis(enzyme=active, marked=ps13, permissive=fundc1, pi=phosphate_c),
    Access(pool=ps13).named("fundc1_ps13_access"),
    synthesis(active, 0 * U / T, source="Optional pulse of accessible active PGAM5-S."),
    degradation(active, 0.05 / T, source="Match cytosolic CK2 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
