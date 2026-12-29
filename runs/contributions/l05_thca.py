"""Reactome R-HSA-192331, MAR01652 and RHEA:16867.
Start at a conditional peroxisomal 24E enoyl ester of 3alpha,
7alpha,12alpha-trihydroxy-5beta-cholestanoate. The 24R,25R
hydrate supplies 24-oxo ester via NAD-dependent oxidation.
SCPx releases propionyl-CoA and BAAT substrate choloyl-CoA.
Track C27 as C24 plus C3, with two esterified CoA after cleavage.
At fixed glycine compare conjugation under limiting free CoA
with and without pristanate entry. Water and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_scpx as px
from runs.contributions.l06_baat import choloyl
from runs.nuclear_inventory import cell


class BileSideChainShortening(px.BranchedShortening):
    source = (
        "R-HSA-192331, BiGG SCPx. Borrow peroxisomal pristanate "
        "dilute rates for both HSD17B4 forms and 1/(U² T) cleavage "
        "for both available SCPx forms. No cytosolic SCP2 activity."
    )


enoyl, hydroxy, keto = (
    cell.stock(px.peroxisome, name, U) for name in (
        "thca_24e_enoyl_coa", "thca_24r_25r_hydroxy_coa", "thca_24_oxo_coa",
    )
)
parts: tuple[Component, ...] = (
    BileSideChainShortening(
        whole=px.dbp.active, hyd=px.hyd, dh=px.dh, intact=px.full, cut=px.cut,
        unsaturated=enoyl, hydroxy=hydroxy, keto=keto, nad=px.dbp.nad,
        nadh=px.dbp.nadh, coa=px.coa, shorter=choloyl, propionyl=px.propionyl,
    ),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enoyl, hydroxy, keto)}
