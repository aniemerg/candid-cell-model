"""Can an entry-ready BBSome retain basal Rabin8 during PKD2 delivery?

Compare BBS2 entry and Rab8-GTP supply at fixed IFTAP, basal GEF and
Rab8-GDP with binding enabled or off. Include the complex in both coat
and GEF totals. Keep the distinct TGN GEF cohort out of this comparison.
Only existing free Rab8 hydrolysis resets the nucleotide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_rabin8 import gef, resting, active, exchange
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_nphp5 import waiting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalRecruitment(Component):
    source = (
        "R-HSA-5617815, PMID 17574030 and 21273506. Assume intact "
        "BBSomes at the base. Restrict recruitment to the IFTAP-accessible "
        "cohort under l08_iftap admission. Hold one RAB3IP per coat before "
        "entry, with unchanged exchange activity and no departure of bound "
        "GEF from the base. Borrow 1 T capture and 0.5 T dwell from IFTAP. "
        "Share free GEF with existing loss at a 2/T ceiling."
    )
    coat: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=ceiling * mobile, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    bind = cycle(rate=capture * coat * mobile,
                 per_cycle=[spend(1, coat), spend(1, mobile), form(1, held)])
    release = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, mobile), form(1, coat)])
    activate = cycle(rate=exchange.activity * held * inactive * donor,
                     per_cycle=[move(1, inactive, engaged), move(1, donor, displaced)], publish_extent=True)


held = cell.stock(cytosol, "basal_bbsome_rab3ip", U)
route = BasalRecruitment(coat=waiting, mobile=gef, held=held, inactive=resting,
                         engaged=active, donor=gtp, displaced=gdp)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {held: 0 * U}
