"""PMID 27720643, human SF3b structure. Count one SF3B1 with
SF3B3, SF3B5 and PHF5A as core. Assume incoming SF3B2:SF3B4
joins that core after SMN release. SF3B6 permissive. Order is
illustrative. No additional methyl transfer. Compare limiting core
at matched PRMT9 substrate for DDX42 occupancy and U2 supply.
Each assembled unit contains one core and one delivered SF3B2
through RNA loading. Keep both cohorts closed over assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_ddx42 import sf3b
from runs.nuclear_inventory import cell, nucleus


class Sf3bCompletion(Component):
    source = "Assume stable 1:1 incorporation on the 1 T SMN delivery scale at unit core."
    core: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=capture * core * cargo,
                     per_cycle=[move(1, cargo, product), spend(1, core)], publish_extent=True)


core = cell.stock(nucleus, "sf3b1_sf3b3_sf3b5_phf5a", U)
delivered = cell.stock(nucleus, "delivered_sf3b2_sf3b4", U)
parts: tuple[Component, ...] = (Sf3bCompletion(core=core, cargo=delivered, product=sf3b),)
start: dict[Stock, Quantity] = {core: 1 * U, delivered: 0 * U}
