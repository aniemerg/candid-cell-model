"""O15182, CPX-7281, PMID 22307388 and PMID 23591820. Select
the CETN3 variant of human TREX-2. Supply GANP with PCID2 and DSS1
before centrin loading instead of supplying the centrin-bearing
l04_eny2.ganp cohort. Vary nuclear CETN3 at fixed ENY2 and compare
SAGA recruitment and pore delivery. Count one centrin from ganp
through partial and all added TREX-2 carrier states. The preexisting
carrier cohort retains its unspecified centrin isoform.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_eny2 import GanpCompletion, ganp
from runs.nuclear_inventory import cell, nucleus


class CentrinLoading(GanpCompletion):
    source = (
        "Assume stable one-to-one loading precedes both ENY2 encounters "
        "in this pulse. Borrow the 1 T unit-input GANP assembly scale. "
        "Neither ordered assembly nor relative isoform affinity measured."
    )


scaffold = cell.stock(nucleus, "ganp_pcid2_dss1", U)
centrin = cell.stock(nucleus, "available_cetn3", U)
parts: tuple[Component, ...] = (
    CentrinLoading(partial=scaffold, subunit=centrin, carrier=ganp),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, centrin: 0 * U}
