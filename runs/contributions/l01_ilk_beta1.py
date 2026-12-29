"""Reactome R-HSA-432897. Compete for accessible beta1 cytoplasmic tails.

Compare talin attachment with and without added alpha-IPP. Both new pools
retain one tail and one IPP. Count two ACTB equivalents per occupied bridge
in addition to the pre-existing untethered bridge cohort.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.contributions.l01_ipp import AdhesionBridges, free
from runs.contributions.l12_krit1 import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IlkAnchor(Component):
    source = (
        "PMID 20005845, alpha-parvin-bound ILK pseudokinase domain engages "
        "integrin beta tails. Assume access on assembled LIMS2-ILK-PARVA "
        "and one available tail per complex. Restrict to initially vacant "
        "tails, lump co-occupancy outside this cohort. Match kindlin-2 "
        "tail association and release, allow exit after filament release. "
        "Use its 3/T ceiling for docking versus bundling."
    )
    receptor: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    mobile_access = share(complex_pool, capacity=ceiling * complex_pool, grant=proportional)
    bound_access = share(anchored, capacity=ceiling * anchored, grant=proportional)
    dock = cycle(rate=association * receptor * complex_pool,
                 per_cycle=[spend(1, receptor), spend(1, complex_pool), form(1, anchored)],
                 publish_extent=True)
    depart = cycle(rate=release * anchored,
                   per_cycle=[spend(1, anchored), form(1, receptor), form(1, complex_pool)])


# Keep the same two-site crosslink kinetics after membrane recruitment.
docked = cell.stock(cytosol, "beta1_cpx10313", U)
bridge = cell.stock(cytosol, "beta1_cpx10313_actb_pair", U)
parts: tuple[Component, ...] = (
    IlkAnchor(receptor=tail, complex_pool=free, anchored=docked),
    AdhesionBridges(mobile=docked, polymer=filament, bridges=bridge).named("beta1_ipp_bridge"),
)
start: dict[Stock, Quantity] = {docked: 0 * U, bridge: 0 * U}
