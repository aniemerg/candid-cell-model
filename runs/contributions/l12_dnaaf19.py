"""Reactome R-HSA-9993531, epithelial motile cilium doublets.

DNAAF19 is CCDC103 (NCBI Gene 388389). PMID 25572396 reports direct
microtubule binding at approximately 12 nm spacing and suggests two
units per outer arm. Assume each unit is a dimer in this scenario.
The 24 nm outer arm register is distinct from the 96 nm CCDC39 repeat.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_spokes import motor
from runs.nuclear_inventory import cell


class OuterArmRegister(Component):
    source = (
        "Supply external positions on intact MIP-bearing doublets. "
        "Assume two sequential stable dimer captures per register, "
        "independent of arm availability. Require the docking complex "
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
    docking_set: Stock = reads_amount(U)
    equipped: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(dimer, capacity=ceiling * dimer, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    install = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=association * subunit * subunit / 2,
                 per_cycle=[spend(2, subunit), form(1, dimer)])
    initiate = cycle(rate=capture * vacant * dimer,
                     per_cycle=[move(1, vacant, first), spend(1, dimer)])
    complete = cycle(rate=capture * first * dimer,
                     per_cycle=[move(1, first, ready), spend(1, dimer)])
    equip = cycle(rate=capture * ready * docking_set,
                  per_cycle=[move(1, ready, equipped), spend(1, docking_set)])
    dock = cycle(rate=install * delivered * equipped,
                 per_cycle=[move(1, equipped, used), move(1, delivered, active)], publish_extent=True)


subunit, dimer, vacant, first, ready, delivered, used = (
    cell.stock(cilium, name, U) for name in (
        "available_dnaaf19", "dnaaf19_dimer", "outer_arm_doublet_register",
        "single_dnaaf19_dimer_register", "paired_dnaaf19_dimer_register",
        "delivered_outer_arm", "used_dnaaf19_register",
    )
)


class OuterDockingSet(Component):
    source = (
        "Reactome R-HSA-9993673. PMID 34715025 bovine tracheal "
        "cryo-EM resolves the ODAD1:ODAD3 coiled coil and ODAD2, "
        "ODAD4 and calaxin. Assume one of each per human site. "
        "Lump recruitment of the remaining partners into a single "
        "effective step at 1/T for unit inputs. Assume stable assembly "
        "and no requirement for a particular calcium occupancy."
    )
    odad1: Stock = reads_amount(U)
    odad3: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    odad2: Stock = reads_amount(U)
    odad4: Stock = reads_amount(U)
    clxn: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * U * T), nonnegative=True)
    pair = cycle(rate=association * odad1 * odad3,
                 per_cycle=[spend(1, odad1), spend(1, odad3), form(1, core)])
    assemble = cycle(rate=loading * core * odad2 * odad4 * clxn,
                     per_cycle=[move(1, core, complete), spend(1, odad2),
                                spend(1, odad4), spend(1, clxn)], publish_extent=True)


odad1, odad3, core, odad2, odad4, clxn, docking_set, equipped = (
    cell.stock(cilium, name, U) for name in (
        "available_odad1", "available_odad3", "odad1_odad3", "available_odad2",
        "available_odad4", "available_clxn", "outer_arm_docking_set", "equipped_dnaaf19_register",
    )
)
assembly = OuterDockingSet(odad1=odad1, odad3=odad3, core=core, odad2=odad2,
                           odad4=odad4, clxn=clxn, complete=docking_set)
route = OuterArmRegister(subunit=subunit, dimer=dimer, vacant=vacant, first=first, ready=ready,
                         docking_set=docking_set, equipped=equipped, delivered=delivered,
                         used=used, active=motor)
parts: tuple[Component, ...] = (assembly, route)
# Compare delivered motor use across ODAD4 inputs. Ready, equipped and
# used hold four DNAAF19 chains each. Only equipped and used hold a set.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (subunit, dimer, vacant, first, ready, delivered, used,
                       odad1, odad3, core, odad2, odad4, clxn, docking_set, equipped)
}
