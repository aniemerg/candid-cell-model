"""Reactome R-HSA-9993531, epithelial motile cilium doublets.

DNAAF19 is CCDC103 (NCBI Gene 388389). PMID 25572396 reports direct
microtubule binding at approximately 12 nm spacing and suggests two
units per outer arm. Assume each unit is a dimer in this scenario.
The 24 nm outer arm register is distinct from the 96 nm CCDC39 repeat.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_odad import docking
from runs.contributions.l12_spokes import motor
from runs.nuclear_inventory import cell


class OuterArmRegister(Component):
    source = (
        "Supply external positions on intact MIP-bearing doublets. "
        "Assume two sequential stable dimer captures per register, "
        "independent of arm availability. Consume one docking complex "
        "and use a distinct delivered outer arm pulse. Match 1 T "
        "installation at unit partners as for inner arms. Assign the "
        "same effective ATP demand per installed arm and leave used "
        "registers occupied even after pooled motor retirement."
    )
    subunit: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    docking: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(dimer, capacity=ceiling * dimer, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    install = parameter(1 / (U * U * T), nonnegative=True)
    pair = cycle(rate=association * subunit * subunit / 2,
                 per_cycle=[spend(2, subunit), form(1, dimer)])
    initiate = cycle(rate=capture * vacant * dimer,
                     per_cycle=[move(1, vacant, first), spend(1, dimer)])
    complete = cycle(rate=capture * first * dimer,
                     per_cycle=[move(1, first, ready), spend(1, dimer)])
    dock = cycle(rate=install * delivered * ready * docking,
                 per_cycle=[spend(1, docking), move(1, ready, used), move(1, delivered, active)], publish_extent=True)


subunit, dimer, vacant, first, ready, delivered, used = (
    cell.stock(cilium, name, U) for name in (
        "available_dnaaf19", "dnaaf19_dimer", "outer_arm_doublet_register",
        "single_dnaaf19_dimer_register", "paired_dnaaf19_dimer_register",
        "delivered_outer_arm", "used_dnaaf19_register",
    )
)
route = OuterArmRegister(subunit=subunit, dimer=dimer, vacant=vacant, first=first, ready=ready,
                         delivered=delivered, docking=docking, used=used, active=motor)
parts: tuple[Component, ...] = (route,)
# Compare motor recruitment at fixed delivered input. Count two chains
# in free dimer and first, four in ready and used. No initial motile pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (subunit, dimer, vacant, first, ready, delivered, used)}
