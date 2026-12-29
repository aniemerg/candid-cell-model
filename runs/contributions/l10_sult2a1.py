"""At fixed PAPS compare BPNT1 demand and cholesterol sulfation
with or without cytosolic glycolithocholate in an optional hepatic
cohort. Start after uptake. Retain sulfate conjugate before secretion.
One bile salt is retained and one PAPS becomes PAP per transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_sult2b1 import pap, paps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HepaticBileSaltSulfation(Component):
    source = (
        "Q06520 Human-GEM MAR01846. Primary hepatocyte formation "
        "of glycolithocholate 3-sulfate J Lipid Res 26 (1985) 1431. "
        "Borrow product identity only. Assume buffered protons, fixed "
        "competent sites during catalysis and independent 1 U half "
        "scales with 1/T turnover before substrate inhibition."
    )
    enzyme: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * bile / (bile + 1 * U) * donor / (donor + 1 * U),
        per_cycle=[move(1, bile, sulfate), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_sult2a1", U)
glca = cell.stock(cytosol, "glycolithocholate", U)
conjugate = cell.stock(cytosol, "glycolithocholate_3_sulfate", U)
route = HepaticBileSaltSulfation(enzyme=active, bile=glca, sulfate=conjugate, donor=paps, spent=pap)
parts: tuple[Component, ...] = (
    route, degradation(active, 0.05 / T, source="Optional finite cohort. Borrow SULT2B1 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, glca: 0 * U, conjugate: 0 * U}
