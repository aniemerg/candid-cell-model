"""MAR03354 alkyl-glycerone reduction. PMID 41948891 supports
peroxisomal DHRS7B across ether species including C16:0. Use this
assignment because the AKR1A1 gene rule lacks direct support here.

Compare NADPH available to DHRS7B ester reduction with or without
a hexadecanol pulse to AGPS. One C16 ether backbone and phosphate
survive, one NADPH becomes NADP+ per reduction. Hold the 1-O-alkyl
product pending sn-2 acylation, distinct from palmitoyl LPA.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_dhrs7b import AcylGlyceroneReduction, active, nadph, nadp
from runs.contributions.l11_agps import ether
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EtherPresentation(Component):
    source = (
        "Borrow AGPS ester presentation timescale 1 T. Treat access to "
        "the cytosolic face as effective transfer with unresolved carrier."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    expose = flow(source=inside, target=outside, rate=delivery * inside, publish_total=True)


accessible = cell.stock(cytosol, "peroxisome_face_hexadecyl_dhap", U)
product = cell.stock(cytosol, "peroxisome_face_1_o_hexadecyl_sn_glycerol_3_phosphate", U)
# Reuse DHRS7B in the low-occupancy limit at the ester coefficient
# 1/(U² T). Competition is for NADPH, steric exclusion is unresolved.
route = AcylGlyceroneReduction(enzyme=active, ketone=accessible, alcohol=product,
                               donor=nadph, spent=nadp).named("ether_dhrs7b")
parts: tuple[Component, ...] = (EtherPresentation(inside=ether, outside=accessible), route)
start: dict[Stock, Quantity] = {accessible: 0 * U, product: 0 * U}
