"""Q96B67. PMC4938174 reports prolonged beta2 receptor endosomal
residence with ARRDC3 in cultured cells. Select the arrestin-free
endosomal cohort. Exclude held receptors from recycling and the
ZDHHC detour, leaving endosomal signaling unresolved. Count held
once in both receptor and reader balances.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_adrb2 import internal
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdrenergicRetention(InhibitorBinding):
    source = (
        "Assume one endosomal ARRDC3 site per receptor, borrowing "
        "1/(U T) association and 0.5/T release from adaptor binding. "
        "Release restores the intact receptor without obligatory tagging."
    )


free = cell.stock(cytosol, "endosomal_arrdc3", U)
held = cell.stock(cytosol, "arrdc3_adrb2", U)
parts: tuple[Component, ...] = (
    AdrenergicRetention(inhibitor=free, partner=internal, bound=held),
    Access(pool=free).named("endosomal_arrdc3_access"),
    synthesis(free, 0.1 * U / T, source="Assume replacement of one free U per 10 T."),
    degradation(free, 0.1 / T, source="Assume free lifetime 10 T like ANKRD13D."),
)
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U}
