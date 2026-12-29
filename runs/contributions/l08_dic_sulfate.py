"""Human-GEM 2.2.0 MAR04863 and MAR04867 Q9UBX3. Reversible 1:1 dianion
exchange by the existing SLC25A10. Use matrix sulfate from UCP5/6
and cytosolic inorganic sulfate from SLC13A1, excluding extracellular
SULF1 product. Assume rapid outer membrane access and equal volumes.

Compare mitochondrial complex II substrate and cytosolic PAPSS2
supply during a BBOX1 succinate pulse with different matrix sulfate
amounts. Each net import moves one succinate into matrix and one
sulfate out. Malate can substitute for succinate and feed MDH2.
No extra transporter synthesis or loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import succinate as cyt
from runs.contributions.l03_slc25a10 import active, malate_c, malate_m, phosphate_c, phosphate
from runs.contributions.l03_tmlhe import succinate as matrix
from runs.contributions.l03_ucp5 import sulfate
from runs.contributions.l08_slc13a1 import inside
from runs.contributions.l09_turnover import Access


class DicarboxylateSulfate(Component):
    source = (
        "Borrow the existing SLC25A10 unit midpoints and 1/T turnover. "
        "Give its malate/phosphate requests priority. Only residual "
        "capacity serves the sulfate routes. This approximates competition "
        "without altering the primary route. Use matched defaults "
        "for both turnover parameters."
    )
    carrier: Stock = reads_amount(U)
    sc: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    uc: Stock = reads_amount(U)
    um: Stock = reads_amount(U)
    mc: Stock = reads_amount(U)
    mm: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    pm: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # Expand the unused fraction to keep all terms nonnegative.
    _unused = ((1 * U + mc + pc + mm + pm) * (1 * U) + mc * mm + pc * pm)
    _fraction = _unused / (1 * U + mc + pc) / (1 * U + mm + pm)
    _rate = turnover * carrier * _fraction / (1 * U + sc + mc + uc) / (1 * U + sm + mm + um)
    malate_in = cycle(rate=_rate * mc * um,
                      per_cycle=[move(1, mc, mm), move(1, um, uc)], publish_extent=True)
    malate_out = cycle(rate=_rate * mm * uc,
                       per_cycle=[move(1, mm, mc), move(1, uc, um)], publish_extent=True)
    entry = cycle(rate=_rate * sc * um, per_cycle=[move(1, sc, sm), move(1, um, uc)], publish_extent=True)
    exit_c4 = cycle(rate=_rate * sm * uc, per_cycle=[move(1, sm, sc), move(1, uc, um)], publish_extent=True)


route = DicarboxylateSulfate(carrier=active, sc=cyt, sm=matrix, uc=inside, um=sulfate,
                          mc=malate_c, mm=malate_m, pc=phosphate_c, pm=phosphate)
parts: tuple[Component, ...] = (route, Access(pool=sulfate).named("matrix_sulfate_access"))
start: dict[Stock, Quantity] = {}
