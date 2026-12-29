"""R-HSA-8944219. PMID 16754661 cell-free binding and skin
localization support collagen XVI recognition by alpha1beta1.
Select a smooth muscle context with optional preassembled receptors
distinct from the alpha6beta1 laminin pool. Assume exported trimers
become immobilized locally with one accessible contact apiece.

Hold filament and talin inputs fixed. Secreted ligand can retain
talin otherwise available to beta3. Count one receptor and talin
per engaged or adherent complex and one trimer per adhesion.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_col7_export import TypeVIISecretion
from runs.contributions.l02_tenascin import TenascinContact
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXVITrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944219. Assume 1 U/T assembly at 3 U mature chains."


class TypeXVIContact(TenascinContact):
    source = (
        "PMID 16754661. Borrow matrix binding 1/(U T), 2 T residence "
        "and 3/T engaged access from the tenascin model. Assume talin "
        "engagement before ligand capture and fixed divalent cations."
    )


chain, folded, loaded, outbound, golgi, site, engaged, adhesion = states = tuple(
    cell.stock(cytosol, "col16a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "matrix",
                  "available_itga1_itgb1_talin", "adhesion")
)
receptor = cell.stock(cytosol, "surface_itga1_itgb1", U)
parts: tuple[Component, ...] = (
    TypeXVITrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xvi_export"),
    TypeVIISecretion(cargo=golgi, secreted=site).named("type_xvi_matrix_delivery"),
    TalinAttachment(tracks=filament, tail=receptor, talin=talin,
                    attached=engaged).named("alpha1beta1_talin"),
    TypeXVIContact(site=site, engaged=engaged, adhesion=adhesion),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, receptor)}
