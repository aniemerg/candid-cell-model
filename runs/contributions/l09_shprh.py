"""Reactome R-HSA-8943007, PMIDs 17130289 and 17108083.
Borrow the mono-Ub entry branch and RAD6B choice of the existing
HLTF cohort. SHPRH engagement holds one PCNA ring, RAD18:UBE2B,
charged UBE2N:UBE2V2 and two Ub equivalents in total. Count both
complexes before comparing free partner amounts or K63 product.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_hltf as h
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ShprhExtension(h.ClampExtension):
    source = (
        "Assume matching access to the same nuclear cohort as HLTF. "
        "Borrow lumped 1 T recruitment at unit inputs and 1/T first "
        "extension, without assigning subsequent chain length."
    )


active = cell.stock(nucleus, "active_shprh", U)
bound = cell.stock(nucleus, "shprh_pcna_rad18_ubc13_complex", U)
parts: tuple[Component, ...] = (
    ShprhExtension(ligase=active, partner=h.partner, ring=h.ring, charged=h.charged,
                   bound=bound, empty=h.empty, marked=h.marked),
    Access(pool=active).named("shprh_access"),
    Access(pool=h.charged).named("charged_ubc13_access"),
    Access(pool=h.ring).named("monoub_pcna_access"),
    synthesis(active, 0 * U / T, source="Conditional SHPRH pulse as for HLTF."),
    degradation(active, 0.05 / T, source="Borrow free HLTF 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
