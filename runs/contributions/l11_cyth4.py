"""Conditional CYTH4-positive cell with shared ARF1 and ARF5.

Vary ARF5-GDP at equal enzyme and compare beta1 uptake and ARF1
availability for COPI. Count each switch including bound effectors
and one displaced GDP per incoming GTP. No exchange on ARF6 here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_arf1 import inactive, active
from runs.contributions.l11_iqsec1 import gdp as five, gtp as switched
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DualArfExchange(Component):
    source = (
        "Q9UIA0 PMID 10652308 recombinant CYTH4 exchange specificity, "
        "human blood-cell expression. Assume membrane-recruited enzyme "
        "and rapid GDP-client equilibration between accessible membrane "
        "regions. Borrow CYTH1 competing substrate form, equal 1 U "
        "half-scales and 2/T maximum per enzyme at 1 U GTP. Assume "
        "activated ARF1 can enter the common Golgi cohort."
    )
    enzyme: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    loaded1: Stock = reads_amount(U)
    loaded5: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    turnover = parameter(2 / (U * T), nonnegative=True)
    _rate = turnover * enzyme * donor / (1 * U + one + five)
    first = cycle(rate=_rate * one, per_cycle=[move(1, one, loaded1), move(1, donor, displaced)],
                  publish_extent=True)
    second = cycle(rate=_rate * five, per_cycle=[move(1, five, loaded5), move(1, donor, displaced)],
                   publish_extent=True)


enzyme = cell.stock(cytosol, "membrane_active_cyth4", U)
parts: tuple[Component, ...] = (
    DualArfExchange(enzyme=enzyme, one=inactive, five=five, loaded1=active, loaded5=switched,
                    donor=gtp, displaced=gdp),
    synthesis(enzyme, 0 * U / T, source="Optional supply includes PH-dependent recruitment."),
    degradation(enzyme, 0.1 / T, source="Borrow CYTH2 free lifetime of 10 T for active residence."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
