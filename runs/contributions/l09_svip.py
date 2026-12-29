"""Q8NHG7. PMID 17872946 supports ER-localized SVIP and
competition with gp78 for VCP. PMC3207442 describes VIM binding
at p97 N domains. Model reversible sequestration before UFD1-NPL4
recruitment. No direct displacement of assembled complexes and
no inference that all ER clients use gp78. Compare motor loading
for ERLIN2 and ribosomal cargo at equal VCP supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import hexamer
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SvipContact(InhibitorBinding):
    source = (
        "One functional SVIP patch per unloaded hexamer. Do not "
        "resolve individual N-domain occupancy. Assume mutually "
        "exclusive capture on the UFD1 1 T unit-input scale and "
        "2 T mean residence. No ATP debit for passive retention."
    )


patch = cell.stock(cytosol, "er_membrane_svip_sites", U)
held = cell.stock(cytosol, "svip_retained_vcp", U)
parts: tuple[Component, ...] = (
    SvipContact(inhibitor=patch, partner=hexamer, bound=held),
    Access(pool=patch).named("svip_patch_access"),
    synthesis(patch, 0 * U / T, source="Optional membrane-anchored SVIP input."),
    degradation(patch, 0.1 / T, source="Borrow 10 T unoccupied lifetime from UBXD1."),
)
start: dict[Stock, Quantity] = {patch: 0 * U, held: 0 * U}
