"""PMID 17379597 reports BCORL1 on the E-cadherin promoter,
repression of a CDH1 reporter and a partial CtBP contribution
to tethered repression. Assume permissive DNA partners for
BCORL1 recruitment. Model residual inhibition as site masking
and the CtBP increment as retention until CtBP1 leaves. This
ordering and selection of CtBP1 are hypotheses. The PRC1.1
targeting pool of BCOR remains separate.

At equal BCORL1 compare CtBP1 pulses for CDH1 templates, translation
and CtBP1 retained by Pinin. Include both states in the promoter
and BCORL1 totals and one CtBP1 in the longer-lived footprint.
No chromatin chemistry assumed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_zeb2 import vacant
from runs.contributions.l07_ctbp import CtBPContact, ctbp1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class BcorlOccupancy(PromoterBinding):
    source = "Borrow ZEB1-like 1/(U T) footprint capture and 2 T residence."


free, bound, held = states = tuple(cell.stock(nucleus, k, U) for k in (
    "available_bcorl1", "cdh1_bcorl1", "cdh1_bcorl1_ctbp1",
))
parts: tuple[Component, ...] = (
    BcorlOccupancy(free=free, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    Access(pool=bound).named("cdh1_bcorl1_access"),
    # Free BCORL1 has a second draw from PRC1.1 assembly in l09_prc2627. One policy, here.
    Access(pool=free).named("l09b_available_bcorl1_access"),
    CtBPContact(reader=ctbp1, free=bound, bound=held).named("cdh1_bcorl1_retention"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
