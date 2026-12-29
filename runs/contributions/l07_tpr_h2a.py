"""P12270. PMID 33091126 places TPR downstream of NXF1 loading
for efficient export of short intron-poor RNAs in human cells.
Use canonical SLBP-bound H2A as a candidate short cargo (TAP route
PMID 15611298). This substrate choice is a transfer hypothesis.
Test an extra docking contribution only, without inferring direct
RNA binding or changing SLBP-independent export.

Compare basket extension at matched NUP98, initial TPR and loaded
histone RNA. Follow cytosolic H2A message and NXF1-NXT1 recycling.
The existing dock flow transfers one intact RNA-SLBP-receptor set,
with receptor release still downstream. Count one TPR unit per
anchor or primed anchor and two per extended basket. Independent
of MAD and ERK footprint occupancy. Hepatocyte totals and 55 h
half-life cannot calibrate active S-phase basket density in U.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions import l04_h2a_slbp as h, l08_zc3hc1 as basket


class BasketDocking(Component):
    source = (
        "Assume saturating twofold maximum enhancement with 1 U "
        "basket midpoint. Preserve the 2/(U T) NUP98 docking law "
        "without TPR. No autonomous transfer in the absence of pores."
    )
    primary: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    docking: Flow = reads_flow(U / T)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _sites = primary + primed + 2 * extended
    enhance = control(target=docking, replace=docking.baseline * (1 + _sites / (midpoint + _sites)))


processing, = (part for part in h.parts if isinstance(part, h.H2AProcessing))
parts: tuple[Component, ...] = (
    BasketDocking(primary=basket.anchor, primed=basket.primed,
                  extended=basket.extended, docking=processing.dock),
)
start: dict[Stock, Quantity] = {}
