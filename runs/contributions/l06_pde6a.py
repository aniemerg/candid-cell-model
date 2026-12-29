"""Rod-specific transport of a preassembled PDE6A:B:G2 pulse.
Leave optional direct ciliary delivery off. Count one PDE6A in each
cargo, intermediate and l05_gnat1 enzyme state. Follow transducin
capture and cGMP alongside competing INPP5E and RAB28 delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_pde6d import carrier, switch, recycling
from runs.contributions.l05_gnat1 import free, cilium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RodPrenylTransit(Component):
    source = (
        "P16499, PMIDs 11063588 and 25809480 rod PDE6 prenyl-tail "
        "binding and structural studies. Select a fully shielded route "
        "with one PDE6D per catalytic chain. Assume equivalent sites, "
        "rapid transit after both bind, and successive ARL3-GTP releases "
        "at l01_pde6d 1/(U T) per available site. No obligatory order "
        "between alpha and beta. l01_pde6d recycles both carriers."
    )
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    shielded: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    release = parameter(1 / (U*T), nonnegative=True)
    capture = cycle(rate=2 * bind * cargo * carrier, per_cycle=[move(1, cargo, first), spend(1, carrier)])
    transit = cycle(rate=bind * first * carrier, per_cycle=[move(1, first, shielded), spend(1, carrier)])
    unmask = cycle(rate=2 * release * shielded * switch,
                   per_cycle=[move(1, shielded, partial), move(1, switch, returning)])
    anchor = cycle(rate=release * partial * switch,
                   per_cycle=[move(1, partial, enzyme), move(1, switch, returning)], publish_extent=True)


cargo = cell.stock(cytosol, "prenylated_rod_pde6_abgg", U)
first = cell.stock(cytosol, "rod_pde6_one_carrier", U)
shielded = cell.stock(cilium, "rod_pde6_two_carriers", U)
partial = cell.stock(cilium, "rod_pde6_one_carrier", U)
parts: tuple[Component, ...] = (
    RodPrenylTransit(cargo=cargo, carrier=carrier, first=first, shielded=shielded,
                     switch=switch, partial=partial, returning=recycling, enzyme=free),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, first, shielded, partial)}
