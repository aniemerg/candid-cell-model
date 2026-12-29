"""Reactome R-HSA-5623508. Compare COPI recruitment with and without
a rod opsin pulse at fixed GBF1. Include both new pools in cargo and
GBF1 totals and the ternary in GDP-Arf4. Loading hands selected cargo
directly to ASAP1 without adding another GTP-Arf4 molecule.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_arf4 import inactive, selected
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_gbf1 import free
from runs.contributions.l12_spata7 import golgi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CargoExchange(Component):
    source = (
        "PMID 29025970 frog retina and recombinant human proteins support "
        "cargo-dependent GBF1-Arf4 assembly. Assume opsin recruits mobile "
        "GBF1 before GDP-Arf4 binds. Borrow ARF1-GBF1 capture, escape, "
        "exchange and allocation rates. Lump GTP loading and engagement "
        "of the same receptor, releasing GBF1 for either Golgi route."
    )
    cargo: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    gef_access = share(gef, capacity=ceiling * gef, grant=proportional)
    docking_access = share(docked, capacity=ceiling * docked, grant=proportional)
    complex_access = share(ternary, capacity=ceiling * ternary, grant=proportional)
    dock = cycle(rate=capture * gef * cargo,
                 per_cycle=[spend(1, gef), move(1, cargo, docked)])
    leave = cycle(rate=release * docked,
                  per_cycle=[form(1, gef), move(1, docked, cargo)])
    engage = cycle(rate=capture * docked * substrate,
                   per_cycle=[spend(1, substrate), move(1, docked, ternary)])
    abort = cycle(rate=release * ternary,
                  per_cycle=[form(1, substrate), move(1, ternary, docked)])
    load = cycle(rate=exchange * ternary * donor,
                 per_cycle=[move(1, ternary, product), move(1, donor, displaced), form(1, gef)],
                 publish_extent=True)


docked = cell.stock(cytosol, "golgi_opsin_gbf1", U)
ternary = cell.stock(cytosol, "golgi_opsin_gbf1_arf4_gdp", U)
parts: tuple[Component, ...] = (
    CargoExchange(cargo=golgi, gef=free, docked=docked, substrate=inactive,
                  ternary=ternary, product=selected, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {docked: 0 * U, ternary: 0 * U}
