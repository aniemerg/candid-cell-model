"""Constrain the existing TRH-site route before glutaminyl cyclization.

P20396 row 869141 (IBA, granule). PMID 16204236, AtT20 pulse-chase
studies, links initial PC1 processing at trans-Golgi to regulated sorting.
Represent just the tracked l02_qpct site in a neuroendocrine context.
Cyclized product counts a mature site assuming all other maturation,
including amidation, is efficient. This does not estimate chain yield.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, flow, parameter, proportional,
    reads_amount, reads_flow, share,
)
from runs.contributions.l02_qpct import arrived, processing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RegulatedSorting(Component):
    source = (
        "PMID 16204236. Assume saturable PC1-dependent access to the "
        "existing granule route. At 1 U enzyme and 1 U precursor recover "
        "the original 0.5/T processing hazard. Allow slower competing "
        "constitutive exit of unprocessed tracer, with fate unresolved."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bypassed: Stock = reads_amount(U)
    granule_route: Flow = reads_flow(U / T)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    constitutive = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=limit * precursor, grant=proportional)
    process = control(target=granule_route, replace=turnover * enzyme * precursor / (half + precursor))
    bypass = flow(source=precursor, target=bypassed, rate=constitutive * precursor)


pc1 = cell.stock(cytosol, "trans_golgi_active_pcsk1", U)
bypassed = cell.stock(cytosol, "trh_constitutive_exit", U)
sorting = RegulatedSorting(enzyme=pc1, precursor=arrived, bypassed=bypassed, granule_route=processing.expose)
parts: tuple[Component, ...] = (
    sorting,
    synthesis(pc1, 0.1 * U / T, source="Assume effective delivery and activation at trans-Golgi."),
    degradation(pc1, 0.1 / T, source="Borrow the illustrative 10 T QPCT lifetime."),
    # Loss and proSAAS holding (l02_prosaas) both draw on active PC1.
    Access(pool=pc1).named("trans_golgi_pcsk1_access"),
)
# Compare cyclized sites and bypass at equal proTRH input with altered PC1
# availability. Golgi + bypass + exposed + cyclized counts all arrivals.
start: dict[Stock, Quantity] = {pc1: 1 * U, bypassed: 0 * U}
