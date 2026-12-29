"""Optional neuronal calcium pulse. Compare cofilin inhibition and
filament release at matched calcium and variable CaMKIV supply.
Both paths draw on the same inactive LIMK1. One ATP phosphate each
on active CaMKIV and activated LIMK1 until reset or retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_adipor1 import camkk2, calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_rock2 import limk, activated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalciumRelay(Component):
    source = (
        "PMC2781398, calcium-dependent neurite outgrowth in cultured "
        "cells and CaMKIV phosphorylation of LIMK1 Thr508. Select "
        "CaMKK2 as upstream CaMKK, restricting CaMKIV to a cytosol-"
        "accessible cohort. Borrow l03_adipor1 rapid CaM activation "
        "with 1 U calcium half-scale and 1 T per transfer at saturating "
        "signal and unit partners. Assume activated kinase persists "
        "until retirement. Allow two unit encounters per T."
    )
    signal: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    allocation = share(resting, capacity=limit * resting, grant=proportional)
    prime = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=prime * upstream * available * atp * signal / (1 * U + signal),
                    per_cycle=[move(1, available, kinase), move(1, atp, adp)], publish_extent=True)
    activate = cycle(rate=turnover * kinase * resting * atp,
                     per_cycle=[move(1, resting, active), move(1, atp, adp)], publish_extent=True)


available = cell.stock(cytosol, "available_camk4", U)
kinase = cell.stock(cytosol, "active_camk4", U)
parts: tuple[Component, ...] = (
    CalciumRelay(signal=calcium, upstream=camkk2, available=available, kinase=kinase,
                 resting=limk, active=activated, atp=atp_c, adp=adp_c),
    synthesis(available, 0 * U / T, source="Optional neuronal CaMKIV supply."),
    degradation(available, 0.1 / T, source="Borrow 10 T CaMKK2 lifetime."),
    degradation(kinase, 0.1 / T, source="Assume same lifetime after activation."),
)
start: dict[Stock, Quantity] = {available: 0 * U, kinase: 0 * U}
