"""Mesenchymal coexpression pulse. Vary alpha8 at fixed ER beta1
and alpha11. Compare collagen receptor export and talin supply.
Count one beta1 and alpha8 from dimer through contact, one coat
unit in loaded and one talin in attached and contact. Blocked holds
one ICAP1. Only contact consumes a nephronectin site.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_itga11 import AlphaElevenInhibition
from runs.contributions.l02_tenascin import TenascinContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_itga11_export import CollagenReceptorAssembly, beta
from runs.contributions.l12_krit1 import TalinAttachment, filament, icap, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NephronectinContact(TenascinContact):
    source = (
        "P53708 PMC2682901 alpha8 beta1 recognition of nephronectin. "
        "Prefer exposed nephronectin sites because PMC2710129 reports "
        "cryptic recognition in intact tenascin-C. Extend alpha11 "
        "ordering to alpha8, assume permissive ions and one accessible "
        "site per talin-associated heterodimer. Borrow 1 T encounter "
        "and 2 T residence without a matrix concentration calibration."
    )


alpha, dimer, loaded, outbound, golgi, receptor, blocked, attached, site, contact = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_itga8", "er_itga8_itgb1", "copii_itga8_itgb1", "outbound_itga8_itgb1",
        "golgi_itga8_itgb1", "surface_itga8_itgb1", "itga8_itgb1_icap1",
        "itga8_itgb1_talin", "matrix_nephronectin_site", "nephronectin_itga8_itgb1_talin",
    )
)
parts: tuple[Component, ...] = (
    CollagenReceptorAssembly(alpha=alpha, beta=beta, dimer=dimer).named("itga8_pair"),
    Budding(cargo=dimer, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("itga8_export"),
    SurfaceDelivery(arrived=golgi, exposed=receptor).named("itga8_delivery"),
    AlphaElevenInhibition(tail=receptor, inhibitor=icap, blocked=blocked).named("itga8_icap"),
    TalinAttachment(tracks=filament, tail=receptor, talin=talin, attached=attached).named("itga8_talin"),
    NephronectinContact(site=site, engaged=attached, adhesion=contact),
    Access(pool=alpha).named("er_itga8_access"),
    synthesis(alpha, 0 * U / T, source="Optional folded ER alpha8 cohort."),
    degradation(alpha, 0.05 / T, source="Match unpaired alpha11 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
