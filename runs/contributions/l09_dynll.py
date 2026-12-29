"""Reactome 99 R-HSA-1632843, cytosolic AMBRA1 binding to DLCs.

PMID 20921139 supports microtubule anchoring. Pool DYNLL1 and DYNLL2
as available anchoring units, without imposing a heterodimer or taking
light chains from the ciliary dynein-2 stock. PMC8742259 motivates
the nuclear cyclin D route. Only unanchored new AMBRA1 enters that
route here. Competition for nascent protein is a hypothesis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_ambra1 import receptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class Anchoring(Component):
    source = (
        "R-HSA-1632843. Assume a 1 T recruitment time at unit anchor "
        "availability matching the effective import time. Assume 2 T basal "
        "residence, distinct from stimulus-induced motor dissociation."
    )
    soluble: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    anchor = cycle(rate=binding * soluble * sites,
                   per_cycle=[spend(1, soluble), spend(1, sites), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, soluble), form(1, sites)])
    deliver = flow(source=soluble, target=nuclear, rate=entry * soluble, publish_total=True)


soluble = cell.stock(cytosol, "new_ambra1", U)
sites = cell.stock(cytosol, "dynll_anchor_sets", U)
bound = cell.stock(cytosol, "dynll_ambra1", U)
routing = Anchoring(soluble=soluble, sites=sites, bound=bound, nuclear=receptor)
parts: tuple[Component, ...] = (
    routing, Access(pool=soluble).named("ambra1_routing"),
    synthesis(soluble, 0.1 * U / T, source="Redirect original l09_ambra1 supply before import."),
)
# Sites plus bound is the finite anchor cohort. Existing nuclear AMBRA1
# remains available while the new pool partitions.
start: dict[Stock, Quantity] = {soluble: 0 * U, sites: 0.5 * U, bound: 0 * U}
