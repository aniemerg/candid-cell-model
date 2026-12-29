"""R-HSA-8944227. Select the COL22A1 homotrimer at tissue junctions.
No obligatory incorporation of COL12A1 assumed. PMID 24428702
supports alpha2beta1 recognition. Supply preassembled receptors only
in an appropriate junction context. Count one accessible contact per
locally deposited trimer without resolving individual recognition sites.

Use the actin-dependent beta1 pathway, sharing talin with alpha1beta1
and alpha6beta1. Count a trimer in each adhesion, a receptor and talin
in both receptor complexes. Compare laminin attachment at fixed talin
and increasing COL22A1 in a coexpressing cell.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_tenascin import TenascinContact
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXXIITrimer(ProcollagenHomotrimer):
    source = "Q8NFW1. Assume 1 U/T at 3 U ER chains and full local deposition after Golgi exit."


class TypeXXIIContact(TenascinContact):
    source = (
        "PMID 24428702. Assume the type XVI site scale of 1/(U T) "
        "association, 2 T mean residence and 3/T engaged receptor access."
    )


chain, folded, loaded, outbound, golgi, site = states = tuple(
    cell.stock(cytosol, "col22a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "matrix")
)
receptor = cell.stock(cytosol, "surface_itga2_itgb1", U)
engaged = cell.stock(cytosol, "itga2_itgb1_talin", U)
adhesion = cell.stock(cytosol, "col22a1_itga2_itgb1_talin", U)
parts: tuple[Component, ...] = (
    TypeXXIITrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xxii_export"),
    SurfaceDelivery(arrived=golgi, exposed=site).named("type_xxii_delivery"),
    TalinAttachment(tracks=filament, tail=receptor, talin=talin,
                    attached=engaged).named("alpha2beta1_talin"),
    TypeXXIIContact(site=site, engaged=engaged, adhesion=adhesion),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, receptor, engaged, adhesion)}
