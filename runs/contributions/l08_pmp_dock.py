"""Dock an additional class I PMP cohort, separate from PEX26 and PEX3.

Reactome R-HSA-9603784, PMIDs 16980692 and 18174172. Preferential
docking of loaded PEX19 motivates ignoring empty carrier binding during
this pulse. Use only the PEX3 sites produced by direct insertion or
supplied as a defined membrane cohort. PEX26 retains its original
background docking route. Compare PEX26 capture at equal PEX26 message
and varying additional cargo. Count both loaded and docked in the shared
carrier balance and count docked with membrane PEX3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_pex19 import free
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l08_pex3_release import pex3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClassIDocking(Component):
    source = (
        "Assume stable one-client carrier and single receptor equivalents. "
        "Borrow PEX26 binding scale for both steps, with two unit client "
        "pools setting the synthetic PEX19 allocation ceiling. No nucleotide "
        "charge for docking. Bound material waits for insertion."
    )
    carrier: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(carrier, capacity=ceiling * carrier, grant=proportional)
    load = cycle(rate=association * carrier * cargo,
                 per_cycle=[spend(1, carrier), spend(1, cargo), form(1, pair)])
    bind = cycle(rate=docking * pair * receptor,
                 per_cycle=[spend(1, pair), spend(1, receptor), form(1, docked)],
                 publish_extent=True)


cargo = cell.stock(cytosol, "additional_class_i_pmp", U)
pair = cell.stock(cytosol, "pex19_class_i_pmp", U)
docked = cell.stock(peroxisome, "membrane_pex3_pex19_class_i_pmp", U)
route = ClassIDocking(carrier=free, cargo=cargo, pair=pair, receptor=pex3, docked=docked)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {cargo: 0 * U, pair: 0 * U, docked: 0 * U}
