"""PMID 20573900, PMC2905051. ASTN2 association and decreased
surface ASTN1 support an uptake-sensitive interpretation. Vary
available ASTN2 at fixed pits and compare CDH2 contacts. Keep the
single endosomal return route and count free surface, bound and
internal ASTN1 together. No inference about migration speed.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l11_astn1 import traffic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AstrotactinSorting(Component):
    source = (
        "Assume rapid reusable adaptor encounters with 1 U midpoint "
        "and half basal uptake without ASTN2. Normalize to the previous "
        "pooled uptake at 1 U. Carrier allocation against CDH2 contacts "
        "remains with l11_astn1. No cargo degradation in this pulse."
    )
    adaptor: Stock = reads_amount(U)
    uptake: Flow = reads_flow(U / T)
    basal = parameter(0.5, within=(0, 1))
    _gain = basal + 2 * (1 - basal) * adaptor / (1 * U + adaptor)
    promote = control(target=uptake, replace=uptake.baseline * _gain)


adaptor = cell.stock(cytosol, "accessible_astn2", U)
parts: tuple[Component, ...] = (
    AstrotactinSorting(adaptor=adaptor, uptake=traffic.enter),
    synthesis(adaptor, 0.05 * U / T, source="Assume supply balancing reference uptake cohort."),
    degradation(adaptor, 0.05 / T, source="Illustrative 20 T membrane lifetime."),
)
start: dict[Stock, Quantity] = {adaptor: 1 * U}
