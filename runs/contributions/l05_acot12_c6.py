"""MAR11544 RHEA:40116. Supply only a finite cytosolic hexanoyl
ester pulse. Matrix and peroxisomal C6 esters remain separate.
Released hexanoate shares the octanal route into the matrix for
ACSM1 activation. One CoA returns to the cytosolic pool. No CoA
crosses with the free acid. ATP and ADP regulate without being spent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_acot12 import AcetylHydrolase, active, coa, atp_c, adp_c
from runs.contributions.l10_octanal import hexanoate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HexanoylHydrolase(AcetylHydrolase):
    source = (
        "Transfer the direction of nucleotide regulation from human "
        "acetyl-CoA assays PMC4148856. Assume dilute mixed substrates "
        "and a minor C6 slope of 0.03/(U T), one tenth the reference "
        "acetyl slope. Human C6 activity remains uncertain."
    )


ester = cell.stock(cytosol, "hexanoyl_coa", U)
parts: tuple[Component, ...] = (
    HexanoylHydrolase(enzyme=active, acetyl=ester, free=coa, acetate=hexanoate,
                      atp=atp_c, adp=adp_c, activity=0.03 / (U * T)),
)
start: dict[Stock, Quantity] = {ester: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=ester).named("bl_l05_acot12_c6_ester_access"),
)
