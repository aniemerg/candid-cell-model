"""P61513 eL43, distinct from eL37. Human structural role PMID 23636399.
Zinc assignment by similarity in UniProt. Assume one nuclear zinc per
C4 site. Yeast pre-rRNA probing doi:10.1038/s41467-017-00761-8 supports
early interdomain contacts involving eL43 and uL4. Resolve an optional
uL4/RPL7/RPL8 particle lacking eL43 and RPL21. Count eL43 first in
this subset without inferring obligate order.

Reassign particles from l06_rpl4.intermediate. Each loaded chain or
completed capture retains a zinc. Follow RPL21 demand and RIOX1
substrate availability at fixed zinc shared with RPS27 and RPL37.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_rpl37 as large
from runs.contributions.l06_rpl4 import intermediate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation
from runs.contributions import translation as tr
from runs.contributions.l05_rps3a import Es1Import


class El43Loading(large.El37Assembly):
    source = "Borrow eL37 loading and assembly at 4/(U T) and metal release at 0.5/T."


message, inactive, engaged, new = (cell.stock(cytosol, key, U) for key in (
    "rpl37a_message", "rpl37a_short_tail", "rpl37a_engaged", "new_rpl37a",
))
apo = cell.stock(nucleus, "apo_rpl37a", U)
loaded = cell.stock(nucleus, "zinc_rpl37a", U)
waiting = cell.stock(nucleus, "rpl4_rpl7_rpl8_before_rpl37a_rpl21", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=new).named("translate_rpl37a"),
    tr.MessageDecay(message=message, inactive=inactive).named("rpl37a_decay"),
    Es1Import(new=new, arrived=apo).named("import_rpl37a"),
    degradation(new, 0.2 / T, source="Borrow eS1 loss without converting hepatocyte hours."),
    degradation(apo, 0.05 / T, source="Match eL37 apo loss."),
    Access(pool=new).named("new_rpl37a_access"),
    Access(pool=apo).named("apo_rpl37a_access"),
    Access(pool=loaded).named("zinc_rpl37a_access"),
    El43Loading(apo=apo, zinc=large.small.exchangeable, loaded=loaded, waiting=waiting, ready=intermediate),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, new, apo, loaded, waiting)}
