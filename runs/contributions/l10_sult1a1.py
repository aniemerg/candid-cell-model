"""Human-GEM MAR08534, RHEA:67877. Compare nuclear THRA capture
at matched T3 entry with varying DIO1-derived 3,3'-T2. Each conjugate
retains all iodines and one sulfate, yielding one PAP for BPNT1.
Assume conjugates stay cytosolic during this optional pulse.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l10_sult2b1 import pap, paps
from runs.contributions.l11_dio1 import product, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IodothyronineSulfation(Component):
    source = (
        "PMID 10199779 recombinant human SULT1A1 P50225 apparent Km "
        "29.1 µM T3 and 0.14 µM T2 at 50 µM PAPS. Use PAPS Km "
        "0.65 µM at 0.1 µM T2 for both. Borrow DIO1 and PAPST1 scales "
        "1 µM/U. Assume shared acceptor site, independent donor occupancy, "
        "equal 1/T turnover and buffered proton."
    )
    enzyme: Stock = reads_amount(U)
    t3: Stock = reads_amount(U)
    t2: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _a = t3 / (29.1 * U)
    _b = t2 / (0.14 * U)
    _available = turnover * enzyme * donor / (0.65 * U + donor) / (1 + _a + _b)
    conjugate3 = cycle(rate=_available * _a, per_cycle=[
        move(1, t3, three), move(1, donor, spent)], publish_extent=True)
    conjugate2 = cycle(rate=_available * _b, per_cycle=[
        move(1, t2, two), move(1, donor, spent)], publish_extent=True)


active = cell.stock(cytosol, "active_sult1a1", U)
t3s = cell.stock(cytosol, "triiodothyronine_4_prime_sulfate", U)
t2s = cell.stock(cytosol, "t2_33prime_diiodothyronine_sulfate", U)
reaction = IodothyronineSulfation(enzyme=active, t3=product, t2=inactive, donor=paps,
                                  spent=pap, three=t3s, two=t2s)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional active pulse without replenishment."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, t3s: 0 * U, t2s: 0 * U}
