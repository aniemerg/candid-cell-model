"""Terminal reserve association competes with SNAP25 assembly and SYN1 marking.

Count one delivered VAMP2 equivalent, one SYN1 and one polymer unit per
tether. VAMP2 traces vesicle material without specifying direct contact
or copies per vesicle. Include PICALM-returned carriers in the same pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_syn1 import syn
from runs.contributions.l08_vglut1 import vesicle
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kif1a import terminal
from runs.nuclear_inventory import cell


class SynapsinTether(Component):
    source = (
        "P17600 GO:0106006 PMID 2110562 and presynaptic microscopy "
        "PMID 2536030. Assume simultaneous availability of unmarked "
        "SYN1, F-actin and carrier, lump assembly intermediates. Borrow "
        "SYN1 bundling 1/(U^2 T) capture and 0.5/T release, replacing "
        "one actin contact with membrane. No effect on lumen content."
    )
    mobile: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    anchor = cycle(rate=bind * mobile * actin * carrier,
                   per_cycle=[move(1, carrier, reserve), spend(1, actin), spend(1, mobile)],
                   publish_extent=True)
    detach = cycle(rate=off * reserve,
                   per_cycle=[move(1, reserve, carrier), form(1, actin), form(1, mobile)])


reserve = cell.stock(vesicle, "syn1_actb_vamp2_reserve", U)
parts: tuple[Component, ...] = (
    Access(pool=terminal).named("terminal_vamp2_access"),
    SynapsinTether(mobile=syn, actin=filament, carrier=terminal, reserve=reserve),
)
start: dict[Stock, Quantity] = {reserve: 0 * U}
