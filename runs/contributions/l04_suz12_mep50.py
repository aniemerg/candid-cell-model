"""PMID 16712789. Use the reported SUZ12-MEP50 association
for the surplus nuclear cohort. Assume one of each and that
bound proteins temporarily leave free PRMT5 and PIAS2 capture
pools. These exclusions are a competition hypothesis. No effect
on assembled PRC2 or direct histone catalysis is inferred.
Compare equal nuclear WDR77 and PRMT5 with varying free SUZ12
for octamer formation, H2A marking and SUZ12 SUMOylation.
One held unit counts once toward each protein. Free WDR77 loss
remains in l07_wdr77.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_suz12 import client
from runs.contributions.l07_wdr77 import wdr77
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


held = cell.stock(nucleus, "suz12_mep50", U)
parts: tuple[Component, ...] = (
    Access(pool=client).named("free_suz12_access"),
    # Assume unit partner encounter over 1 T and 2 T residence.
    CapPartner(cap=client, partner=wdr77, occupied=held,
               association=1 / (U * T)).named("suz12_mep50_binding"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
