"""At fixed ARL5B and ARL1 cohorts vary active SYS1-ARFRP1.
Compare membrane GARP with golgin-245 recruitment and return of PHETA
cargo. Count both local and displaced ARL5B in GTP totals. Keep the
existing Ragulator-driven entry and local hydrolysis. The displaced
pool can hydrolyze before returning, yielding GDP-ARL5B and Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arfrp1 import upstream
from runs.contributions.l11_arl5b import active, resting, switch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArlFiveReturn(Component):
    source = (
        "Q13795 PMID 31575603 ARFRP1 upstream of ARL5-dependent GARP "
        "and ARL1-dependent golgin recruitment. Model maintenance of "
        "TGN ARL5B after initial arrival as reversible redistribution "
        "from adjacent membranes. Assume GTP retention on displacement "
        "and no direct GEF reaction by ARFRP1. Borrow ARL1 1 T "
        "unit recruitment and 2 T residence, reuse ARL5B hydrolysis "
        "for the displaced fraction. Buffer water. The existing local "
        "reset still treats phosphate implicitly."
    )
    signal: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    leave = flow(source=membrane, target=displaced, rate=release * membrane)
    recruit = flow(source=displaced, target=membrane, rate=recruitment * signal * displaced,
                   publish_total=True)
    reset = cycle(rate=switch.hydrolysis * displaced,
                  per_cycle=[move(1, displaced, inactive), form(1, pi)], publish_extent=True)


mobile = cell.stock(cytosol, "extra_tgn_arl5b_gtp", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("tgn_arl5b_access"),
    Access(pool=mobile).named("displaced_arl5b_access"),
    ArlFiveReturn(signal=upstream, membrane=active, displaced=mobile, inactive=resting, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {mobile: 0 * U}
