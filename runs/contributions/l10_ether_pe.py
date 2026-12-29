"""MAR07599. Compare a finite 1-O-hexadecyl-2-arachidonoyl-sn-glycerol
pulse against its absence at equal PCYT2 input. Under donor limitation
measure diversion from diacyl PE supply to PIGG and CMP return to CMPK1.
One ether backbone and one phosphoethanolamine enter each plasmanyl PE.
Stop before vinyl ether formation. Free AGMO substrate lacks the acyl chain.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_selenoi import active
from runs.contributions.l03_slc25a36 import cmp_c
from runs.contributions.l05_cept_pe import EthanolamineTransfer
from runs.contributions.l12_sgpl1 import cdp_ethanolamine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EtherHeadTransfer(EthanolamineTransfer):
    source = (
        "Q9C0D9 PMC7397746, human EPT1 lysate assay ranks AAG 16–20:4 "
        "above DAG 18:0–20:4. Treat inherited dag port as ether acceptor "
        "here. Assume twofold advantage over l03_selenoi dilute generic "
        "DAG coefficient, 2/(U² T), with shared head allocation, rapid "
        "Golgi access and buffered H+. No measured intracellular rate."
    )


aag = cell.stock(cytosol, "golgi_aag_o16_0_20_4", U)
plasmanyl = cell.stock(cytosol, "golgi_plasmanyl_pe_o16_0_20_4", U)
reaction = EtherHeadTransfer(enzyme=active, head=cdp_ethanolamine, dag=aag,
                             cmp=cmp_c, pe=plasmanyl, activity=2 / (U * U * T))
parts: tuple[Component, ...] = (reaction,)
# Track new product only. Preformed AAG requires explicit supply.
start: dict[Stock, Quantity] = {aag: 0 * U, plasmanyl: 0 * U}
