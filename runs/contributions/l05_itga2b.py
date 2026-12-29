"""R-HSA-349603 PMID 2010551 implicates both alphaIIb beta3
and alpha2 beta1 in human platelet adhesion to immobilized TSP.
Select the former with permissive ions. Supply preassembled receptors
and matrix contacts in a platelet-like surface comparison. Model
one patch per contact independent of THBS1 trimer multiplicity.
Borrow alphaV beta3 talin capture and the 1 T unit encounter, 2 T
residence and 3/T access of tenascin binding. Compare available
talin for beta1 as matrix contacts accumulate. Include talin in
both attached and ligated states. No aggregation dynamics.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_tenascin import BetaThreeAttachment, TenascinContact, filament, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlateletContact(TenascinContact):
    source = __doc__


receptor, engaged, site, bound = (
    cell.stock(cytosol, name, U) for name in (
        "surface_itga2b_itgb3", "itga2b_itgb3_talin", "matrix_thbs1_site", "thbs1_itga2b_itgb3_talin",
    )
)
parts: tuple[Component, ...] = (
    BetaThreeAttachment(tracks=filament, tail=receptor, talin=talin, attached=engaged).named("itga2b_talin"),
    PlateletContact(site=site, engaged=engaged, adhesion=bound),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, engaged, site, bound)}
