"""Conditional ER C16 dehydration upstream of the existing TECR reaction.

Supply the 3R isomer on the cytosolic ER face. Follow NADPH demand
and palmitoyl-CoA availability for CPT1. Count hydroxy substrate and
trans intermediate once each in the C16 and CoA balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_tecr import c16
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HexadecenoylSupply(Component):
    source = (
        "Q5VWC8 PMID 18554506 in vitro human HACD4, apparent Km 6.8 "
        "micromolar 3-hydroxypalmitoyl-CoA at 37 C. Select this C16 "
        "assay substrate without extending its Km to very long chains. "
        "Assume 10 micromolar accessible substrate per U and one "
        "turnover/T at saturation as a comparison with HACD1. Buffer "
        "water, assume net dehydration with product removed by TECR. "
        "No obligatory channeling or native C16 flux magnitude inferred."
    )
    enzyme: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.68 * U, within=(0.001, 1000))
    dehydrate = flow(source=hydroxy, target=enoyl,
                     rate=turnover * enzyme * hydroxy / (half + hydroxy), publish_total=True)


enzyme = cell.stock(cytosol, "er_active_hacd4", U)
hydroxy = cell.stock(cytosol, "er_3r_hydroxypalmitoyl_coa", U)
route = HexadecenoylSupply(enzyme=enzyme, hydroxy=hydroxy, enoyl=c16)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume balanced ER insertion at unit enzyme.")
loss = degradation(enzyme, 0.1 / T, source="Borrow HACD1 effective lifetime of 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, hydroxy: 0 * U}
