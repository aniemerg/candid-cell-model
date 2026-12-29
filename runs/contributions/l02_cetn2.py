"""CPX-2477, PMID 22307388 and PMC3378895. Nuclear centrin-2
competes with centrin-3 for one GANP:PCID2:DSS1 allotment. Assume
one accessible centrin position before two ENY2 additions, using
the same 1 T unit encounter and stable loading as the CETN3 branch.

Replace preassembled ganp input with scaffold at fixed CETN3.
Vary nuclear CETN2 and compare ENY2 remaining for the SAGA DUB,
H2BK120ub and TREX-2 pore delivery. Both centrin variants merge
after loading. Count one centrin per new scaffold through transport,
without attributing isoform identity to basal carriers.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cetn3 import CentrinLoading, scaffold, ganp
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CentrinTwoLoading(CentrinLoading):
    source = __doc__


centrin = cell.stock(nucleus, "available_cetn2", U)
parts: tuple[Component, ...] = (
    CentrinTwoLoading(partial=scaffold, subunit=centrin, carrier=ganp),
    Access(pool=scaffold).named("ganp_centrin_choice"),
    Access(pool=centrin).named("nuclear_cetn2_access"),
    synthesis(centrin, 0 * U/T, source="Optional nuclear CETN2 arrival."),
    degradation(centrin, 0.05/T, source="Assume 20 T free nuclear residence before loss."),
)
start: dict[Stock, Quantity] = {centrin: 0 * U}
