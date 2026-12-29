"""At equal Golgi PC input, compare ATP8B1 ATP consumption and PLD2
substrate with or without a surface PLSCR4 pulse. Exchange conserves
inner plus outer PC without ATP. Restrict to this delivery cohort,
leaving the distinct ATP8B2 patch to ANO3.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_atp8b1 import inner, outer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfacePcEquilibration(Component):
    source = (
        "Q9NRQ2 RHEA:38571. PMID 23089641 reports divalent-dependent "
        "scrambling with recombinant human protein. Assume preactivated "
        "membrane sites at permissive divalents, equal accessible areas "
        "and a common 1 U midpoint for both leaflets. Maximum 1/T per "
        "site on the ATP8B1 scale. Cellular activity remains unresolved."
    )
    enzyme: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _exchange = turnover * enzyme / (1 * U + inside + outside)
    outward = flow(source=inside, target=outside, rate=_exchange * inside, publish_total=True)
    inward = flow(source=outside, target=inside, rate=_exchange * outside, publish_total=True)


active = cell.stock(cytosol, "active_surface_plscr4", U)
route = SurfacePcEquilibration(enzyme=active, inside=inner, outside=outer)
parts: tuple[Component, ...] = (
    route, Access(pool=outer).named("outer_surface_pc_access"),
    synthesis(active, 0 * U / T, source="Conditional preactivated surface cohort."),
    degradation(active, 0.1 / T, source="Assume 10 T persistence beyond PC delivery."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
