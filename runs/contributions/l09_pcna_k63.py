"""R-HSA-8943040. PMID 18719106 supports polyubiquitinated PCNA.
Continue the stepwise alternative in l09_hltf with purified-system
caveat PMID 22904075. Assume HLTF can rebind a K63 product of
either ligase. Stop counting at tetra-Ub as a finite pulse boundary.
No chain-length threshold or repair outcome inferred. Compare the
remaining charged UBC13 for initial extensions at fixed RAD18 supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_hltf as h
from runs.nuclear_inventory import cell, nucleus


class RepeatClampExtension(h.ClampExtension):
    source = (
        "Assume distributive addition with RAD18:UBE2B recruitment "
        "as for the first transfer. Borrow 1 T association at unit "
        "inputs and 1/T transfer independent of current chain length. "
        "Each intermediate holds the incoming Ub plus prior chain."
    )


tri = cell.stock(nucleus, "k63_triub_k164_pcna", U)
tetra = cell.stock(nucleus, "k63_tetraub_k164_pcna", U)
third = cell.stock(nucleus, "hltf_diub_pcna_rad18_ubc13_ub", U)
fourth = cell.stock(nucleus, "hltf_triub_pcna_rad18_ubc13_ub", U)
parts: tuple[Component, ...] = (
    RepeatClampExtension(ligase=h.hltf, partner=h.partner, charged=h.charged, empty=h.empty,
                         ring=h.marked, bound=third, marked=tri).named("hltf_add_third"),
    RepeatClampExtension(ligase=h.hltf, partner=h.partner, charged=h.charged, empty=h.empty,
                         ring=tri, bound=fourth, marked=tetra).named("hltf_add_fourth"),
)
# Additional Ub balance is 3*(tri + third) + 4*(tetra + fourth).
start: dict[Stock, Quantity] = {s: 0 * U for s in (tri, tetra, third, fourth)}
