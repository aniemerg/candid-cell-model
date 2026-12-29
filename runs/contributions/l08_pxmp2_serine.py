"""MAR04468. PMID 19352492 supports the mouse peroxisomal pore.
Borrow the glycine channel permeability for L-serine as a second
small neutral amino acid, omitting its background flux. Assume
dilute solutes and equal volumes. No measured human coefficient.

At fixed cytosolic L-serine compare SHMT1 and AGXT turnover with
different pore abundance and local pyruvate. Sum free serine in
both pools with net use, tracking one nitrogen transferred to
alanine for each AGXT serine consumed.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l08_pxmp2 import pore
from runs.contributions.l08_pxmp2_ketone import KetonePore
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_asct1 import serine
from runs.contributions.l10_agxt_serine import serine as local


route = KetonePore(channel=pore, local=local, cyt=serine).named("pxmp2_serine")
parts: tuple[Component, ...] = (route, Access(pool=local).named("peroxisomal_serine_access"))
start: dict[Stock, Quantity] = {}
