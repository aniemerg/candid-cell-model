"""Cytosol-accessible PPM1D competes with active p38 retirement.

O15297. PMID 11101524 supports selective removal of the activating
threonine phosphate on p38. Use this specific reaction in place of
a generic serine transfer. Apply to a p38-alpha dominated KHSRP
pulse, with no assignment of beta isoform kinetics. Leave one pTyr
on each product. Include active loss separately in the kinase balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThrRemoval(Component):
    source = (
        "Assume Mg-loaded WIP1, buffered water and no return from the "
        "tyrosine-only form over the pulse. Choose 1/T turnover and "
        "1 U half-saturation to compete with KHSRP modification."
    )
    enzyme: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    reset = cycle(
        rate=turnover * enzyme * kinase / (1 * U + kinase),
        per_cycle=[move(1, kinase, remaining), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ppm1d", U)
remaining = cell.stock(cytosol, "p38_phosphotyrosine_only", U)
parts: tuple[Component, ...] = (
    ThrRemoval(enzyme=active, kinase=p38, remaining=remaining, pi=phosphate_c),
    Access(pool=p38).named("active_p38_access"),
    synthesis(active, 0 * U / T, source="Optional cytosolic PPM1D pulse."),
    degradation(active, 0.1 / T, source="Assume lifetime 10 T as for p38."),
)
start: dict[Stock, Quantity] = {active: 0 * U, remaining: 0 * U}
