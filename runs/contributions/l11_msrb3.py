"""Mitochondrial MSRB3 shares damaged sites and TXN2 with MSRB2.

Count reduced sites from both routes in the existing repaired-site
ledger. Each repair transfers one oxidizing equivalent to the enzyme,
then to TXN2, consuming one matrix NADPH upon TXNRD2 regeneration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l12_msrb2 import damaged, repaired, reduced, oxidized
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ResolvingRepair(Component):
    source = (
        "Q8IXL7 isoform 2 RHEA:24164 repair direction. PMC6488974 "
        "recombinant MSRB3 resolving disulfide and thioredoxin reaction. "
        "Assume access to matrix TXN2 and the same protein R-sulfoxide "
        "sites as MSRB2. Borrow its 2/T reaction scale at unit partners "
        "and 3/T access, with one extra half-T resolution step. "
        "Buffer protons and water. Protect oxidized forms from loss."
    )
    enzyme: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    bridged: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    rearrange = parameter(2 / T, nonnegative=True)
    enzyme_access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    site_access = share(substrate, capacity=limit * substrate, grant=proportional)
    txn_access = share(donor, capacity=limit * donor, grant=proportional)
    repair = cycle(rate=activity * enzyme * substrate,
                   per_cycle=[move(1, substrate, product), move(1, enzyme, intermediate)], publish_extent=True)
    resolve = flow(source=intermediate, target=bridged, rate=rearrange * intermediate)
    reset = cycle(rate=activity * donor * bridged,
                  per_cycle=[move(1, donor, spent), move(1, bridged, enzyme)], publish_extent=True)


active, sulfenic, bridged = (
    cell.stock(matrix, name, U) for name in ("active_msrb3_b", "sulfenic_msrb3_b", "disulfide_msrb3_b")
)
parts: tuple[Component, ...] = (
    ResolvingRepair(enzyme=active, intermediate=sulfenic, bridged=bridged,
                    substrate=damaged, product=repaired, donor=reduced, spent=oxidized),
    synthesis(active, 0 * U / T, source="Optional imported MSRB3 isoform 2 pulse."),
    degradation(active, 0.1 / T, source="Borrow MSRB2 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, sulfenic: 0 * U, bridged: 0 * U}
