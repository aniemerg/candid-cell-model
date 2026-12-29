"""RAC1-GTP partition between WAVE2 capture and ARHGAP25 turnover.

P42331, PMID 26465210 and PMC11362597 support a Rac-directed GAP.
Select RAC1 as a conditional family substrate. Use only accessible
active GAP, leaving regulatory phosphorylation implicit. Compare
WAVE2 recruitment and PIX exchange at fixed total RAC1 and different
active GAP inputs. Count effector-bound RAC1 separately from freely
accessible GDP and GTP states. Hydrolysis leaves GDP on the same
protein and returns one free phosphate, with buffered water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RacGap(Component):
    source = (
        "Borrow ARHGAP31 dilute scale 1/(U T) without transferring "
        "specificity to CDC42. Assume no hydrolysis while effector-bound."
    )
    enzyme: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=efficiency * enzyme * on,
                  per_cycle=[move(1, on, off), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_arhgap25", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional active GAP input."),
    degradation(active, 0.1 / T, source="Assume active residence 10 T as for ARHGAP42."),
    RacGap(enzyme=active, on=rac, off=inactive, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {active: 0 * U}
