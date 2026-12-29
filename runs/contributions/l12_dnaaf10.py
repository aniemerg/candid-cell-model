"""Reactome R-HSA-9969868. Motile airway epithelial cytosol only.

PMC8995097 proposes full-length SPAG1 with RUVBL1/2, WDR92 (DNAAF10)
and PIH1D2 or DNAAF2 in human airway cells. Choose the PIH1D2 branch.
This is a proposed assembly, without claiming simultaneous contacts
or interchangeability with canonical RPAP3:PIH1D1. Compare basal
DNAAF1 visits at fixed ring supply with varying WDR92.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_dnaaf1 import ring
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AirwayAssembly(Component):
    source = (
        "Use one preassociated adaptor pair per hexamer, borrowing the "
        "single-ring approximation from l12_ruvbl. Assume one WDR92 "
        "per complex and reverse-order dissociation. At unit amounts "
        "match 0.25/T canonical capture and 2 T residence, with WDR92 "
        "association four times faster. Keep ring nucleotide state fixed."
    )
    free: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(platform, capacity=ceiling * platform, grant=proportional)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=assembly * free * adaptor,
                 per_cycle=[move(1, free, platform), spend(1, adaptor)])
    unload = cycle(rate=release * platform,
                   per_cycle=[move(1, platform, free), form(1, adaptor)])
    bind = cycle(rate=capture * platform * factor,
                 per_cycle=[move(1, platform, occupied), spend(1, factor)], publish_extent=True)
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, platform), form(1, factor)])


adaptor = cell.stock(cytosol, "spag1_pih1d2_pair", U)
platform = cell.stock(cytosol, "ruvbl_spag1_pih1d2", U)
factor = cell.stock(cytosol, "available_dnaaf10", U)
occupied = cell.stock(cytosol, "ruvbl_spag1_pih1d2_dnaaf10", U)
route = AirwayAssembly(free=ring, adaptor=adaptor, platform=platform, factor=factor, occupied=occupied)
parts: tuple[Component, ...] = (route,)
# Count platform and occupied in both ring and adaptor balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, platform, factor, occupied)}
