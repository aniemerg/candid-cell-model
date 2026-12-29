"""MAR08503. Follow trace L-1,2-propanediol from AKR1B1 in the
optional hepatic ADH1B cohort. Select NAD+ per the equation.
Compare NADH available for LDH at equal C3 input. Net passage to
L-lactate yields two NADH and retains three carbons. Buffer water
and protons. Restrict to low retinol and aminoaldehyde occupancy.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh, lactate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_acetol import diol
from runs.contributions.l10_adh1b import active as adh
from runs.contributions.l10_aldh9a1 import active as aldh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LactaldehydePassage(Component):
    source = (
        "doi:10.1016/0006-3002(61)90048-8 horse liver ADH Ks "
        "12.8 mM L-diol and 0.12 mM L-lactaldehyde. Transfer to "
        "ADH1B provisionally at 1 mM/U with equal 1/T turnover. "
        "Use Human-GEM ALDH9A1 candidate with assumed 1 U midpoint "
        "and 1/T ceiling. Human isoform shares unresolved."
    )
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    finish = parameter(1 / T, nonnegative=True)
    _a = alcohol / (12.8 * U)
    _b = aldehyde / (0.12 * U)
    _sites = turnover * first / (1 + _a + _b) / (1 * U + oxidized + reduced)
    enter = cycle(rate=_sites * _a * oxidized,
                  per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)], publish_extent=True)
    reverse = cycle(rate=_sites * _b * reduced,
                    per_cycle=[move(1, aldehyde, alcohol), move(1, reduced, oxidized)], publish_extent=True)
    clear = cycle(rate=finish * second * aldehyde / (1 * U + aldehyde) * oxidized / (1 * U + oxidized),
                  per_cycle=[move(1, aldehyde, acid), move(1, oxidized, reduced)], publish_extent=True)


intermediate = cell.stock(cytosol, "l_lactaldehyde", U)
parts: tuple[Component, ...] = (
    LactaldehydePassage(alcohol=diol, aldehyde=intermediate, acid=lactate, first=adh,
                        second=aldh, oxidized=nad, reduced=nadh),
    Access(pool=intermediate).named("l_lactaldehyde_access"),
)
start: dict[Stock, Quantity] = {intermediate: 0 * U}
