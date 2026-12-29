"""R-HSA-445813 and PMID 16201970. Select mature Ser19 on
MYL9-bearing heads assembled in l12_myh11. Distinguish this
single-site count from the separate singly modified dimer model
in l03_mylk, whose dimer input stays absent in this comparison.

At fixed Rho activity vary calcium and compare ACTA2 head occupancy
and ACTG2 latch formation. Each transfer retains one head, shifting
one phosphate from ATP to the light chain until MYPT1 reset. Include
attached and ATP-bound heads in the modified total.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_mypt1 import plain, modified
from runs.contributions.l03_mylk import LightChainKinase, enzyme, calcium, atp_c, adp_c


class SmoothHeadActivation(LightChainKinase):
    source = (
        "Transfer the MYLK calcium gate with implicit buffered CaM "
        "and 1/(U² T) kinase coefficient to individual sites. "
        "Assume equal per-site access and no head cooperativity."
    )


parts: tuple[Component, ...] = (
    SmoothHeadActivation(enzyme=enzyme, ca=calcium, resting=plain, active=modified,
                         atp=atp_c, adp=adp_c).named("mylk_myh11_ser19"),
)
start: dict[Stock, Quantity] = {}
