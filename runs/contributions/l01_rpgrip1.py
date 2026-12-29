"""Capture RPGR on the existing connecting-cilium scaffold.

Q96KN7, PMIDs 10958648 and 10958647 support RPGR interaction.
PMID 22183349 discusses connecting-cilium anchoring. Assume a single
RPGR opportunity remains on SPATA7-bound RPGRIP1 and the scaffold
retains opsin passage capacity during occupancy. Resolve RPGR
retention only, without assigning it a transport stoichiometry.

Vary ciliary RPGR with matched SPATA7 and compare scaffold persistence
and summed opsin passage. Each held state retains one of all three
partners. Only the original route supplies basal entry and each
passage moves one periciliary opsin to the same outer segment.
"""
from cellmodel import Component, Quantity, Stock, U, flow, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spata7 import assembled, entry, inner, outer
from runs.nuclear_inventory import cell


class RpgrAnchor(TransContact):
    source = (
        "Assume 1/(U T) capture and 2 T residence, half the scaffold "
        "lifetime. Require RPGR departure before scaffold breakup."
    )


class OccupiedPassage(Component):
    source = "Retain the same incremental opsin gain per assembled scaffold."
    anchor: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    transit = flow(source=pending, target=delivered, rate=entry.gain * anchor * pending,
                   publish_total=True)


free = cell.stock(cilium, "available_rpgr", U)
held = cell.stock(cilium, "spata7_rpgrip1_rpgr", U)
parts: tuple[Component, ...] = (
    Access(pool=assembled).named("rpgrip1_scaffold_access"),
    Access(pool=inner).named("periciliary_opsin_access"),
    RpgrAnchor(receptor=assembled, sites=free, occupied=held),
    OccupiedPassage(anchor=held, pending=inner, delivered=outer),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
