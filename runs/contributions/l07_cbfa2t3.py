"""O75081. PMID 19799863 reports murine erythroid Tal1 association
with Eto2 and Mtgr1 and P4.2 promoter repression. Select the
heteromeric component only for an optional human erythroblast
comparison. Assume one CBFA2T3 and one CBFA2T2 per effective
repressor, with pairing before capture by the TAL1-E47 footprint.
Treat the two repression routes as mutually exclusive for this
interval. No direct binding by free ETO2 to DNA assumed.

At fixed TAL1 and MTGR1 vary ETO2. Follow EPB42 translation and
band 3 anchoring together with CoREST left for bulk K4 turnover.
The blocked state holds one promoter, one TAL1, one E47 and both
corepressors. Add the free pair to both corepressor balances.
The optional nuclear inputs are conserved over occupancy exchange.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tal1 import TalContact, bound
from runs.nuclear_inventory import cell, nucleus


class EtoContact(TalContact):
    source = "Borrow TAL1-CoREST encounter 1/(U T) and 2 T residence for both contacts."


eto2, mtgr1, pair, blocked = (
    cell.stock(nucleus, key, U) for key in
    ("free_cbfa2t3", "free_cbfa2t2", "eto2_mtgr1", "epb42_tal1_eto2_mtgr1")
)
parts: tuple[Component, ...] = (
    EtoContact(reader=eto2, free=mtgr1, bound=pair).named("eto2_mtgr1_pair"),
    RemodelerAccess(pool=pair).named("eto2_mtgr1_access"),
    EtoContact(reader=pair, free=bound, bound=blocked).named("epb42_eto2_repression"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (eto2, mtgr1, pair, blocked)}
