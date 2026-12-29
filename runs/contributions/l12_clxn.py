"""Q9HAE3. doi:10.7554/eLife.84860 reports partial outer arm
retention without calaxin and stabilization in zebrafish. Transfer
the order to a human motile doublet as an alternative to preassembled
five-part sets in l12_dnaaf19. Only stable installation contributes
to the current beat-demand pool. No Ca-dependent switch assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dnaaf19 import ready, core, odad2, odad4, clxn, delivered, equipped, used
from runs.contributions.l12_spokes import motor
from runs.nuclear_inventory import cell


class LateStabilization(Component):
    source = (
        "Assume one ODAD1/3 core and one ODAD2 and ODAD4 each at "
        "an existing register. Borrow unit encounter in 1 T from "
        "OuterArmRegister, with provisional 2 T arm residence until "
        "one CLXN stabilizes it. Allow a vacant incomplete register "
        "to acquire CLXN as well."
    )
    site: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    loose: Stock = reads_amount(U)
    calaxin: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    installed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    build = parameter(1 / (U * U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=build * site * core * two * four,
                     per_cycle=[move(1, site, partial), spend(1, core), spend(1, two), spend(1, four)])
    equip = cycle(rate=capture * partial * calaxin,
                  per_cycle=[move(1, partial, complete), spend(1, calaxin)])
    dock = cycle(rate=capture * partial * arm,
                 per_cycle=[move(1, partial, loose), spend(1, arm)])
    detach = cycle(rate=off * loose,
                   per_cycle=[move(1, loose, partial), form(1, arm)])
    lock = cycle(rate=capture * loose * calaxin,
                 per_cycle=[move(1, loose, installed), spend(1, calaxin), form(1, active)],
                 publish_extent=True)


partial = cell.stock(cilium, "dnaaf19_odad1_to_4", U)
loose = cell.stock(cilium, "dnaaf19_odad1_to_4_arm", U)
parts: tuple[Component, ...] = (
    LateStabilization(site=ready, core=core, two=odad2, four=odad4, partial=partial, arm=delivered,
                      loose=loose, calaxin=clxn, complete=equipped, installed=used, active=motor),
    *(Access(pool=s).named("clxn_access_" + key) for key, s in (
        ("register", ready), ("core", core), ("odad2", odad2), ("odad4", odad4),
        ("arm", delivered), ("calaxin", clxn), ("partial", partial), ("loose", loose),
    )),
)
# Compare stable motor installation at fixed arm supply across CLXN.
# Both new states retain a register and ODAD1-4. Only loose retains an arm.
start: dict[Stock, Quantity] = {partial: 0 * U, loose: 0 * U}
