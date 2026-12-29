"""Q8IYE1. CCDC13-dependent BBS4 localization and coat handoff.

PMID 24816561 supports interaction with PCM1 and promotes BBS4
satellite and ciliary localization in human cells. Use a facilitated
route through the shared PCM1 sites, then transfer localized BBS4
to BBSome lacking BBS4 (PMC3370246). The immediate handoff and
kinetic effect are assumptions. No direct CCDC13:BBS4 bond inferred.

At equal BBS4 and incomplete coats vary mobile CCDC13. Compare summed
satellite occupancy, dynactin loading and fully assembled coat entry.
One occupied site contains a PCM1 opportunity and CCDC13. The ternary
additionally holds BBS4. Closure moves that copy to the shared coat
and frees CCDC13 and the site. No ciliary membrane crossing here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_bbs4_satellite import slots, four
from runs.contributions.l01_bbs5 import open_coat, assembled
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatellitePrime(TransContact):
    source = "Assume PCM1 contact 1/(U T) and 2 T residence as for satellite BBS4."


class CoatHandoff(Component):
    source = (
        "Assume twice basal BBS4 capture on CCDC13-positive sites, "
        "2 T escape and 1/(U T) coat completion like direct closure."
    )
    site: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * primed * incoming,
                 per_cycle=[move(1, primed, localized), spend(1, incoming)])
    release = cycle(rate=escape * localized,
                    per_cycle=[move(1, localized, primed), form(1, incoming)])
    close = cycle(rate=transfer * localized * partial, publish_extent=True,
                  per_cycle=[move(1, partial, complete), spend(1, localized),
                             form(1, site), form(1, scaffold)])


free, primed, localized = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_ccdc13", "pcm1_ccdc13", "pcm1_ccdc13_bbs4",
))
parts: tuple[Component, ...] = (
    SatellitePrime(receptor=free, sites=slots, occupied=primed),
    CoatHandoff(site=slots, scaffold=free, primed=primed, incoming=four,
                localized=localized, partial=open_coat, complete=assembled),
    Access(pool=primed).named("pcm1_ccdc13_access"),
    Access(pool=localized).named("ccdc13_bbs4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
