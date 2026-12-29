"""RHEA:60876 and PMC7337524 Fig 2B. Human HEK293T cells
lacking NUDT16 had 1.3-fold more total NAD-capped RNA. Use only
the direction. Assume the supplied cytosolic NUDT12 substrate is
accessible mRNA with overlapping recognition. Keep its first AMP
in the monophosphate RNA body. Release NMN for the shared salvage
routes. Buffer metal, water and two proton equivalents.

At fixed IDP and VAPA compare 0 and 1 U NAD-capped RNA for free
NUDT16 and IMP production. Include held RNA in NUDT16 balance and
in capped plus decapped RNA totals. Each cleavage yields one NMN.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_nudt16_vapa as cap, l06_nudt12 as nad
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NadRemoval(cap.NudtCap):
    source = "Borrow 1 T unit capture and 1 T cleavage from VAPA as illustrative delays."


held = cell.stock(cytosol, "nudt16_nad_mrna", U)
parts: tuple[Component, ...] = (
    Access(pool=nad.capped).named("nad_mrna_access"),
    NadRemoval(enzyme=cap.hydrolase.active, target=nad.capped, held=held,
               body=nad.decapped, cap=nad.released),
)
start: dict[Stock, Quantity] = {held: 0 * U}
