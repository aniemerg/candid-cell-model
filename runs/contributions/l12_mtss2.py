"""Optional membrane recruitment of MTSS2 (ABBA).

R03 Q765P7 rows 502512, 502516, 502526 (IEA). PMID 18413296 reports
ATP-actin monomer binding and PI(4,5)P2-rich membrane deformation in vitro,
and localization in radial-glia-like C6-R cells. Model accessible WH2
sites in subunit equivalents. No evidence here for direct exclusion of
a motor from F-actin. Only unbound ACTB reaches shared filament growth.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class MembraneMonomerCapture(Component):
    source = (
        "Assume excess membrane docking sites and binding competence only "
        "after recruitment. Use monomer amount as a proxy for ATP-actin, "
        "assuming rapid nucleotide exchange. Ignore turnover of MTSS2 "
        "during this redistribution. Require release before departure. "
        "Set the apparent dissociation amount to 0.1 U for substantial "
        "occupancy at a 1 U monomer pulse. No concentration conversion."
    )
    mobile: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    recruitment = parameter(0.5 / T, nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(docked, capacity=ceiling * docked, grant=proportional)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    arrive = flow(source=mobile, target=docked, rate=recruitment * mobile)
    leave = flow(source=docked, target=mobile, rate=departure * docked)
    bind = cycle(rate=capture * monomer * docked,
                 per_cycle=[spend(1, monomer), spend(1, docked), form(1, held)])
    unbind = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, monomer), form(1, docked)])


mobile = cell.stock(cytosol, "mtss2_mobile", U)
docked = cell.stock(cytosol, "mtss2_docked", U)
held = cell.stock(cytosol, "mtss2_actb", U)
capture = MembraneMonomerCapture(mobile=mobile, docked=docked, monomer=actb_protein, held=held)
parts: tuple[Component, ...] = (capture,)
# Supply mobile for an added cohort. Each held unit counts toward both
# MTSS2 and ACTB. l01_arp already allocates the shared ACTB pool.
start: dict[Stock, Quantity] = {mobile: 0 * U, docked: 0 * U, held: 0 * U}
