"""Competing commitments of matrix NDUFAB1.

O14561 GO:0000036 NAS 21214 and GO:0045271 ISS 21289. Mammalian complex I
contains two copies associated with NDUFA6 and NDUFB9 (PMCID PMC8762328,
Fig 6A). Reserve both at commitment even though they join at different
stages. This is material allocation, not a proposed ordered assembly path.
The precursor, core and stable pools each include two reserved carriers
retired with the complex. Carrier acylation and reloading are implicit.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import expression_sources
from runs.contributions.l10_complex_i import partners, precursor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarrierAllocation(Component):
    source = (
        "Assume one T per fatty acid processing visit, with one T mean free "
        "wait for another visit. Effective pair reservation at 1 U free "
        "matches 0.2 U/T partner supply. Sequential binding is unresolved."
    )
    free: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    engage = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assembly = parameter(0.2 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    present = flow(source=free, target=busy, rate=engage * free)
    recycle = flow(source=busy, target=free, rate=release * busy)
    reserve = cycle(
        rate=assembly * free * free * partner,
        per_cycle=[spend(2, free), spend(1, partner), form(1, committed)],
        publish_extent=True,
    )


free = cell.stock(matrix, "available_ndufab1", U)
busy = cell.stock(matrix, "ndufab1_in_acyl_processing", U)
allocation = CarrierAllocation(free=free, busy=busy, partner=partners, committed=precursor)
parts: tuple[Component, ...] = (
    allocation,
    synthesis(free, 0.5 * U / T, source="Match two carriers per new set plus initial free loss."),
    degradation(free, 0.1 / T, source="Assume 10 T mean free lifetime, protected during visits."),
)
# Equal initial availability and processing occupancy, separate from bound copies.
start: dict[Stock, Quantity] = {free: 1 * U, busy: 1 * U}


# NDUFAB1 (UniProt O14561) supplies the matrix pool read by CarrierAllocation.
# Import the chain before a separate matrix maturation step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ndufab1 = measured_lifetime("NDUFAB1", free)
parts = life_ndufab1.renew(parts)
start.update(life_ndufab1.start)
expression_birth = expression_sources.replace_supply(
    parts, "NDUFAB1", life_ndufab1.arrival, route="matrix_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
