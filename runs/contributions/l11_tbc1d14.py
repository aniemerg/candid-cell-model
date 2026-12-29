"""Vary soluble TBC1D14 at fixed MYO5A and primed PI3KC3 inputs.

Compare motor docking and PI3KC3 recruitment. Both intermediate and loaded
count toward Rab11B and TBC1D14 totals. Loaded also contributes one intact
ULK1 complex to the l09_nedd4l balance and shields it during residence.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_ulk import kinase
from runs.contributions.l11_rab11b import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RecyclingScaffold(Component):
    source = (
        "Reactome R-HSA-8854759. PMID 22613832 reports interaction with "
        "ULK1 and active Rab11 without Rab11 GAP activity. Assume the "
        "available Rab11B isoform, sequential binding and one endosomal "
        "site per intact kinase complex. Borrow MYO5A's unit-pool 1 T "
        "binding and release times. Cap competing demands at 3/T for "
        "three nominal unit hazards. Assume stable bound scaffold."
    )
    free: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    rab_access = share(rab, capacity=ceiling * rab, grant=proportional)
    kinase_access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    free_access = share(free, capacity=ceiling * free, grant=proportional)
    docked_access = share(docked, capacity=ceiling * docked, grant=proportional)
    bind = cycle(rate=binding * free * rab,
                 per_cycle=[move(1, free, docked), spend(1, rab)])
    detach = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, free), form(1, rab)])
    recruit = cycle(rate=recruitment * docked * kinase,
                    per_cycle=[move(1, docked, loaded), spend(1, kinase)], publish_extent=True)
    unload = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, docked), form(1, kinase)])


free = cell.stock(cytosol, "free_tbc1d14", U)
docked = cell.stock(cytosol, "rab11b_tbc1d14", U)
loaded = cell.stock(cytosol, "rab11b_tbc1d14_ulk1", U)
route = RecyclingScaffold(free=free, rab=rab, kinase=kinase, docked=docked, loaded=loaded)
supply = synthesis(free, 0 * U / T, source="Optional scaffold pulse without replenishment.")
loss = degradation(free, 0.05 / T, source="Assume 20 T soluble lifetime as for MYO5A.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U, loaded: 0 * U}
