"""Compare MCAD delivery with free decanoate formation after chain
shortening. Each hydrolysis traps one C10 outside the shuttle and
releases cytosolic CoA. No automatic reentry of free acid. Keep
other optional ACOT7 ester pulses low.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount
from runs.contributions.l03_acot7 import active, route, acyl_c
from runs.contributions.l06_decanoyl import chain, cyt_coa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecanoateRelease(Component):
    source = (
        "MAR20171 RHEA:40060. Use cytosolic O00154. Give preferred "
        "C16 first access per l03_acot7 (PMID 10578051), then apply "
        "its 1 U midpoint and 1/T ceiling to C10 as a comparison "
        "on residual sites. Water and H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    preferred: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    _available = enzyme * (1*U) / (1*U + preferred)
    release = cycle(rate=route.turnover * _available * ester / (1*U + ester),
                    per_cycle=[move(1, ester, acid), form(1, free)], publish_extent=True)


acid = cell.stock(cytosol, "decanoate", U)
parts: tuple[Component, ...] = (
    DecanoateRelease(enzyme=active, preferred=acyl_c, ester=chain, acid=acid, free=cyt_coa),
    Access(pool=chain).named("cytosolic_decanoyl_coa_access"),
)
start: dict[Stock, Quantity] = {acid: 0 * U}
