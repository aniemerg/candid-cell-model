"""Reversible IPP bridges at the cytosolic face of matrix adhesions.

R03 CPX-10313, ComplexTab 1630, GO:0005925 and GO:0051017. The LIMS2-PARVA
assignment is inferred from CPX-10304 by paralogy (ECO:0005546). Follow an
added cohort of intact complexes. The (0) protein multiplicities are unknown.
All amounts and rates are illustrative.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FilamentAccess(Component):
    source = (
        "Assume a common ceiling for withdrawal of accessible polymer by "
        "turnover and bundling. Allow three times the approximate maximum "
        "turnover rate of the default F2RL1 relay (0.9/T), rounded up."
    )
    available: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(available, capacity=ceiling * available, grant=proportional)


class AdhesionBridges(Component):
    source = (
        "PMID 30367047, in vitro F-actin binding (2.3 μM actin) and bundle "
        "microscopy support crosslinking by PINCH-1 and α-parvin WH2 motifs. "
        "Borrow the two-arm mechanism for LIMS2 (CPX-10313 Complex properties). "
        "Model encounters with two filaments by squared polymer abundance. "
        "Assume each bridge masks one ACTB equivalent on each filament from "
        "bulk turnover and track recruitment until release. No filament "
        "lengths, adhesion force or site geometry."
    )
    mobile: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    bridges: Stock = reads_amount(U)
    # At 1 U polymer the capture hazard is comparable to the 0.6/T basal
    # incorporation constant. Assume a mean bridge lifetime of one 4 T run.
    association = parameter(0.6 / (U * U * T), nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    bundle = cycle(
        rate=association * mobile * polymer * polymer,
        per_cycle=[spend(1, mobile), spend(2, polymer), form(1, bridges)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * bridges,
        per_cycle=[spend(1, bridges), form(1, mobile), form(2, polymer)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "cpx10313_available", U)
bridged = cell.stock(cytosol, "cpx10313_actb_pair", U)
access = FilamentAccess(available=filament)
adhesion = AdhesionBridges(mobile=free, polymer=filament, bridges=bridged)
parts: tuple[Component, ...] = (access, adhesion)
# No tracer added by default. Endogenous abundance is unresolved.
start: dict[Stock, Quantity] = {free: 0 * U, bridged: 0 * U}
