"""PMID 25552655. Human cell fractionation and localization
support loss of BBS2 and BBS5 from intact coats with low NPHP5.
Resolve this before gate admission, independently of IFTAP entry.
Pool the departures into one event without assigning a direct
BBS2:BBS5 interaction. Omit trafficking of incomplete coats.

At fixed coat production compare LZTFL1 engagement and BBS2
recycling into BBS7 pairs across CEP290-bound NPHP5 amounts.
Return one folded BBS2 and BBS5 each. Keep the six remaining
subunits together through the initial pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_bbs5 import five
from runs.contributions.l01_bbsome import assembled, two
from runs.contributions.l11_nphp5 import bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoatIntegrity(Component):
    source = (
        "Assume rapid local sampling of NPHP5 with a 1 U half-effect "
        "and maximal subunit loss 0.5/T as for BBS5 escape before "
        "closure. No change in total subunit synthesis."
    )
    coat: Stock = reads_amount(U)
    gate: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    bbs2: Stock = reads_amount(U)
    bbs5: Stock = reads_amount(U)
    loss = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    split = cycle(rate=loss * coat * half / (half + gate),
                  per_cycle=[move(1, coat, residual), form(1, bbs2), form(1, bbs5)], publish_extent=True)


residual = cell.stock(cytosol, "bbsome_without_bbs2_bbs5", U)
parts: tuple[Component, ...] = (
    CoatIntegrity(coat=assembled, gate=bound, residual=residual, bbs2=two, bbs5=five),
)
start: dict[Stock, Quantity] = {residual: 0 * U}
