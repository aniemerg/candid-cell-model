"""Human-GEM 2.2.0 MAR04863 and MAR04867 Q9UBX3. Reversible 1:1 dianion
exchange by the existing SLC25A10. Use matrix sulfate from UCP5/6
and cytosolic inorganic sulfate from SLC13A1, excluding extracellular
SULF1 product. Assume rapid outer membrane access and equal volumes.

Compare mitochondrial complex II substrate and cytosolic PAPSS2
supply during a BBOX1 succinate pulse with different matrix sulfate
amounts. Each net import moves one succinate into matrix and one
sulfate out. Malate can substitute for succinate and feed MDH2.
MAR04871. Include malonate in residual capacity per IUPHAR
Concise Guide 2025/26, doi:10.1111/bph.70235 and sulfate
countertransport per PMID 10585886. Compare ACSF3 activation
with varied sulfate. Match net sulfate efflux attributable to
this pair to C3 entry less return, including activated malonate.
No extra transporter synthesis or loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import succinate as cyt
from runs.contributions.l03_slc25a10 import active, malate_c, malate_m, phosphate_c, phosphate
from runs.contributions.l03_tmlhe import succinate as matrix
from runs.contributions.l03_ucp5 import sulfate
from runs.contributions.l08_slc13a1 import inside
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_acsf3 import malonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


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
    dc: Stock = reads_amount(U)
    dm: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    pm: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    # Expand the unused fraction to keep all terms nonnegative.
    _unused = ((1 * U + mc + pc + mm + pm) * (1 * U) + mc * mm + pc * pm)
    _fraction = _unused / (1 * U + mc + pc) / (1 * U + mm + pm)
    _rate = turnover * carrier * _fraction / (1 * U + sc + mc + uc + dc) / (1 * U + sm + mm + um + dm)
    malonate_in = cycle(rate=_rate * dc * um,
                        per_cycle=[move(1, dc, dm), move(1, um, uc)], publish_extent=True)
    malonate_out = cycle(rate=_rate * dm * uc,
                         per_cycle=[move(1, dm, dc), move(1, uc, um)], publish_extent=True)
    malate_in = cycle(rate=_rate * mc * um,
                      per_cycle=[move(1, mc, mm), move(1, um, uc)], publish_extent=True)
    malate_out = cycle(rate=_rate * mm * uc,
                       per_cycle=[move(1, mm, mc), move(1, uc, um)], publish_extent=True)
    entry = cycle(rate=_rate * sc * um, per_cycle=[move(1, sc, sm), move(1, um, uc)], publish_extent=True)
    exit_c4 = cycle(rate=_rate * sm * uc, per_cycle=[move(1, sm, sc), move(1, uc, um)], publish_extent=True)


malonate_c = cell.stock(cytosol, "malonate", U)
route = DicarboxylateSulfate(carrier=active, sc=cyt, sm=matrix, uc=inside, um=sulfate,
                          mc=malate_c, mm=malate_m, pc=phosphate_c, pm=phosphate,
                          dc=malonate_c, dm=malonate)
parts: tuple[Component, ...] = (
    route, Access(pool=sulfate).named("matrix_sulfate_access"),
    Access(pool=malonate).named("matrix_malonate_access"),
)
start: dict[Stock, Quantity] = {malonate_c: 0 * U}
