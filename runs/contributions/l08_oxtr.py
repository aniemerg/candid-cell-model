"""Finite surface receptor pulse in an OXTR-positive human cell.

P30559 GO:0004990. PMID 19126785 observed about 85% surface recovery
by 4 h in human OXTR-expressing HEK293T cells with restored PLC response.
Model a conserved cohort during redistribution, neglecting synthesis
and destruction. Compare occupied surface receptor and ITPR1 calcium
release with and without recycling at equal ligand and GTP supply.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l09_mrgprx4 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OxtrTraffic(Component):
    source = (
        "Borrow l09_mrgprx4 effective binding and GNAQ exchange. Assume "
        "only occupied surface receptors signal, with ligand retained "
        "as internal cargo after uptake. Use a synthetic 1 T surface "
        "residence before uptake and ~85% recovery over 4 T for an "
        "isolated internal pool. No absolute calibration of T to hours."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    recycling = parameter(0.475 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    # Dissociation and endocytosis compete for the same occupied receptors.
    allocation = share(bound, capacity=ceiling * bound, grant=proportional)
    bind = cycle(rate=association * ligand * free,
                 per_cycle=[spend(1, ligand), move(1, free, bound)])
    unbind = cycle(rate=release * bound,
                   per_cycle=[form(1, ligand), move(1, bound, free)])
    uptake = cycle(rate=entry * bound,
                   per_cycle=[form(1, cargo), move(1, bound, internal)])
    recycle = flow(source=internal, target=free, rate=recycling * internal)
    exchange = cycle(rate=activation * bound * off * donor,
                     per_cycle=[move(1, off, on), move(1, donor, spent)], publish_extent=True)


# Follow the shared cytosolic surface-index convention. Count bound
# once in both balances, free + bound + internal and ligand + bound + cargo.
free = cell.stock(cytosol, "surface_oxtr", U)
bound = cell.stock(cytosol, "occupied_surface_oxtr", U)
internal = cell.stock(cytosol, "internal_oxtr", U)
ligand = cell.stock(cytosol, "external_oxytocin", U)
cargo = cell.stock(cytosol, "internal_oxytocin", U)
traffic = OxtrTraffic(free=free, bound=bound, internal=internal, ligand=ligand,
                      cargo=cargo, off=resting, on=active, donor=gtp, spent=gdp)
parts: tuple[Component, ...] = (traffic,)
# Supply surface cohort and ligand only in the OXTR context.
start: dict[Stock, Quantity] = {
    free: 0 * U, bound: 0 * U, internal: 0 * U, ligand: 0 * U, cargo: 0 * U,
}
