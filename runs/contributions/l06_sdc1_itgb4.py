"""Basal epithelial scenario. Compare plectin recruitment and
beta4 serine marking while varying surface SDC1 at matched laminin.
One bound unit retains a ligated alpha6beta4 with one syndecan.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_hemidesmosome import ligated
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l02_sdc1 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaFourSyndecan(TransContact):
    source = (
        "Reactome 99 R-HSA-2731074, PMC2859518 cytoplasmic domain "
        "binding and epithelial coimmunoprecipitation. Select ligated "
        "alpha6beta4 before plectin capture. Assume temporarily separate "
        "signaling contacts, requiring release before anchorage or "
        "serine marking. No overlapping site inferred. Match SDC1 "
        "1/(U T) encounter and 2 T residence."
    )


bound = cell.stock(cytosol, "laminin332_alpha6_beta4_sdc1", U)
parts: tuple[Component, ...] = (BetaFourSyndecan(receptor=ligated, sites=surface, occupied=bound),)
start: dict[Stock, Quantity] = {bound: 0 * U}
