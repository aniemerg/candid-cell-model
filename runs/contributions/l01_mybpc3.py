"""PKA-dependent loss of resting MYH7 pair support.

Q14896. PMID 31142654 links cardiac MyBP-C phosphorylation and
super-relaxed head occupancy in mouse myocardium. Approximate the
multisite effect by a single effective PKA transfer on free or
occupied contacts. Assume loss of support releases both heads and
prevents immediate recapture. This collapses site heterogeneity and
omits reversal during a short adrenergic pulse.

Vary PKIG at fixed contact and permissive thin-unit input. Compare
resting pairs, motor ATP use and kinase ATP debit separately. Add
two heads per resting pair. One marked contact replaces each free
or occupied contact phosphorylated and retains one ATP phosphate.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount
from runs.contributions.l03_pkig import active, reaction
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_myh7 import heads, contact, folded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PairRelease(Component):
    source = (
        "Borrow PLN low-load PKA transfer 0.25/(U² T). Assume equal "
        "access in both states and instantaneous head liberation."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    _hazard = reaction.activity * kinase * atp
    block = cycle(rate=_hazard * free,
                  per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    unlock = cycle(rate=_hazard * resting,
                   per_cycle=[move(1, resting, marked), form(2, mobile), move(1, atp, adp)],
                   publish_extent=True)


marked = cell.stock(cytosol, "sarcomeric_mybpc3_pka_mark", U)
parts: tuple[Component, ...] = (
    Access(pool=contact).named("mybpc3_contact_access"),
    Access(pool=folded).named("mybpc3_pair_access"),
    PairRelease(kinase=active, free=contact, resting=folded, mobile=heads, marked=marked,
                atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
