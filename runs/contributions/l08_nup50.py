"""Q9UKX7, human Npap60L. PMID 20016008 supports CAS-dependent
release of importin alpha from NUP50. PMID 22130666 supports direct
binding to empty importin alpha5 (KPNA1). Resolve only post-cargo
occupancy. No assumption that short and long isoforms act alike.

A free KPNA1 can enter l08_cse1l directly or visit NUP50 first.
The handoff makes exactly the existing CAS:Ran-GTP:KPNA1 complex.
With finite CAS the route competes with KPNA6 return. Count one
adapter per NUP50-bound intermediate and per CAS export complex.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l08_cse1l import cas, first
from runs.contributions.l08_kpna1 import nuclear
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class BasketHandoff(Component):
    source = (
        "Assume stable pore sites with 1 T capture at unit inputs and "
        "slow escape over 4 T. Borrow the direct CAS loading constant "
        "for displacement and Ran-dependent assembly in one step."
    )
    site: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * site * free,
                 per_cycle=[move(1, free, held), spend(1, site)])
    escape = cycle(rate=release * held,
                   per_cycle=[move(1, held, free), form(1, site)])
    handoff = cycle(rate=exchange * held * carrier * ran,
                    per_cycle=[move(1, held, loaded), spend(1, carrier), spend(1, ran), form(1, site)],
                    publish_extent=True)


site = cell.stock(nucleus, "basket_nup50l", U)
held = cell.stock(nucleus, "nup50l_kpna1", U)
route = BasketHandoff(site=site, free=nuclear, held=held, carrier=cas, ran=ran_gtp, loaded=first)
parts: tuple[Component, ...] = (route, Access(pool=nuclear).named("nuclear_kpna1_access"))
# Optional accessible pore cohort. Site plus held is conserved.
start: dict[Stock, Quantity] = {site: 0 * U, held: 0 * U}
