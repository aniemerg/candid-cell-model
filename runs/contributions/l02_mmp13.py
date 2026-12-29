"""R-HSA-1474197. Type II collagen competes for alignment or turnover.

PMID 8576151 recombinant human MMP13 shows five- to sixfold higher
efficiency with soluble type II than I or III. Use that ratio only
for accessible newly secreted precursors of fibrils. Use PMC3199499
for ordering (5 versus I and 6 versus III at 25 C). Treat fibril
in l02_col2a1 as pre-alignment type II. Exclude already crosslinked
or receptor-bound substrate. No rate ranking for mature fibrils.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l02_mmp14 import fragments
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollagenaseThreeAccess(Component):
    source = "Allow type II pairing plus unit capture. Reserve room for alternate substrates and loss."
    enzyme: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    competition = share(two, capacity=limit * two, grant=proportional)


class CollagenaseThree(Component):
    source = (
        "Use relative efficiencies for productive capture. Match "
        "type II/XI pairing scale for type II. Follow commitment "
        "with MMP14-like 5 T dwell, grouping all chain cuts and "
        "keeping a full fragment set per backbone. Buffer water."
    )
    free: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=capture * free * substrate,
                 per_cycle=[move(1, substrate, held), spend(1, free)])
    cleave = cycle(rate=finish * held,
                   per_cycle=[move(1, held, product), form(1, free)], publish_extent=True)


active = cell.stock(cytosol, "extracellular_active_mmp13", U)
ii = cell.stock(cytosol, "matrix_type_ii_fragment_sets", U)
iii = cell.stock(cytosol, "matrix_type_iii_fragment_sets", U)
parts: tuple[Component, ...] = (
    CollagenaseThreeAccess(enzyme=active, two=fibril),
    synthesis(active, 0 * U / T, source="Optional processed extracellular MMP13 pulse."),
    degradation(active, 0.05 / T, source="Use MMP1 free 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, ii: 0 * U, iii: 0 * U}
for label, substrate, product, relative in (
    ("i", collagen, fragments, 1 / 5),
    ("ii", fibril, ii, 1),
    ("iii", third, iii, 1 / 6),
):
    held = cell.stock(cytosol, "mmp13_held_collagen_" + label, U)
    start[held] = 0 * U
    parts += (CollagenaseThree(free=active, substrate=substrate, held=held,
                              product=product, capture=relative / (U * T)).named("mmp13_" + label),)
# Vary type III availability and compare uncommitted enzyme and
# type II/XI pairing. Include all three held forms in MMP13 totals,
# and three COL2A1 chains per held II or II fragment set.
