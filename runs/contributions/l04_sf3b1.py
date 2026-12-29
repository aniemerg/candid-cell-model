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


class Sf3bCoreAssembly(Component):
    source = (
        "O75533/Q7RTV0, PMID 27720643. Resolve PHF5A contact "
        "with the SF3B1 HEAT domain and require SF3B3 plus SF3B5 "
        "to enter the existing core. Pool transient intermediates "
        "without inferring a stable binary pair. Assume 1 T per "
        "unit partner set as for SF3B2 incorporation."
    )
    scaffold: Stock = reads_amount(U)
    pocket: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    fifth: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    join = cycle(rate=capture * scaffold * pocket * third * fifth,
                 per_cycle=[move(1, scaffold, assembled), spend(1, pocket),
                            spend(1, third), spend(1, fifth)], publish_extent=True)


# Compare PHF5A availability in place of equal preassembled core.
# One copy of each partner stays associated through U2 delivery.
sf3b1, phf5a, sf3b3, sf3b5 = (
    cell.stock(nucleus, key, U) for key in ("free_sf3b1", "free_phf5a", "free_sf3b3", "free_sf3b5")
)
parts += (Sf3bCoreAssembly(scaffold=sf3b1, pocket=phf5a, third=sf3b3, fifth=sf3b5, assembled=core),)
start.update({s: 0 * U for s in (sf3b1, phf5a, sf3b3, sf3b5)})
