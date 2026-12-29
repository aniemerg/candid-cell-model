"""Resolve the proximal DRC8/11 contribution to the DRC5/6 route.

Q86XH1 and Reactome R-HSA-9993560. PMC6859327 links DRC11 loss
to absence of DRC8 and a proximal lobe defect in Chlamydomonas.
Transfer coassembly to human motile cilia, leaving severing activity
unassigned because inferred GO ancestry alone does not establish it.
A matched residual set represents availability, without requiring
a stable soluble subcomplex in vivo.

Replace direct l01_drc5.rest supply with the two subunits and
remaining partners. At matched DRC8 vary DRC11 and compare installed
repeats and waiting DRC5/6 scaffolds. A pair, matched set and every
subsequent assembled unit on this route hold one DRC8 and DRC11.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_drc5 import rest
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class ProximalPair(TransContact):
    source = "Match DRC5/6 association 1/(U T) and 2 T dissociation time."


class MatchPartners(Component):
    source = "Assume commitment at 1/(U T) as in linker completion."
    pair: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=bind * pair * remaining,
                     per_cycle=[move(1, pair, matched), spend(1, remaining)], publish_extent=True)


eight, eleven, pair, remaining = (cell.stock(cilium, label, U) for label in (
    "free_drc8", "free_drc11", "drc8_drc11", "ndrc_remaining_after_910356811",
))
parts: tuple[Component, ...] = (
    ProximalPair(receptor=eleven, sites=eight, occupied=pair),
    Access(pool=pair).named("drc8_drc11_access"),
    MatchPartners(pair=pair, remaining=remaining, matched=rest),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (eight, eleven, pair, remaining)}
