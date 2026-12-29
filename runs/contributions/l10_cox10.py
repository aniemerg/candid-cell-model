"""At fixed mitochondrial farnesyl input, increasing COX10 provides
heme o for COX15 while drawing on heme b sensed by ALAS1 regulation.
One iron-containing ring moves per transfer. Retain the C15 group
in heme o and return one diphosphate to the matrix. Buffer water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_cox15 import heme_o
from runs.contributions.l03_fech import product as heme_b
from runs.contributions.l03_rars2 import ppi
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HemeFarnesylation(Component):
    source = (
        "Q12887 RHEA:28070 and human COX10 PMID 12928484. Treat "
        "matrix-associated heme b as ferrous. Preload a finite "
        "inner-membrane-accessible FPP cohort without assuming "
        "transport from cytosol. Borrow COX15 1/T conversion hazard "
        "at unit enzyme and donor, dilute forward transfer."
    )
    enzyme: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * heme * donor,
        per_cycle=[move(1, heme, product), move(1, donor, released)], publish_extent=True,
    )


active = cell.stock(matrix, "active_cox10", U)
fpp = cell.stock(matrix, "farnesyl_diphosphate", U)
route = HemeFarnesylation(enzyme=active, heme=heme_b, donor=fpp, product=heme_o, released=ppi)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced membrane insertion at 1 U."),
    degradation(active, 0.05 / T, source="Borrow illustrative COX15 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, fpp: 0 * U}
