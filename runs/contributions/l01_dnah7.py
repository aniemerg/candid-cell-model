"""Optional epithelial motile cilium. Supply assembled DNAH7 arms here
instead of at l12_ccdc39.arm. Vary launch capacity and follow completion
of N-DRC repeats and beat demand. Count each arm once through transit,
delivery, partial docking and incremental motor including retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_kif3 import motor
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import slots
from runs.contributions.l12_ccdc39 import arm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InnerArmDelivery(Component):
    source = (
        "R-HSA-9998785, PMID 39537792. Track only the DNAH7-containing "
        "arm as one intact cargo. PMC5896928 supports IFT of a different "
        "inner arm in Chlamydomonas. Assume shared IFT capacity here "
        "without assigning its adapter to DNAH7. Borrow l08_ift_train "
        "unit-input loading and travel times of 1 T and one ATP budget "
        "unit per trip. Pool unloading and rapid carrier return."
    )
    cargo: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    launch = cycle(rate=capture * cargo * kinesin * slot,
                   per_cycle=[move(1, cargo, loaded), spend(1, kinesin), spend(1, slot)])
    unload = cycle(rate=transit * loaded * atp,
                   per_cycle=[move(1, loaded, delivered), form(1, kinesin), form(1, slot),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


cargo = cell.stock(cytosol, "preassembled_dnah7_arm", U)
loaded = cell.stock(cilium, "dnah7_arm_on_ift", U)
parts: tuple[Component, ...] = (
    InnerArmDelivery(cargo=cargo, kinesin=motor, slot=slots, loaded=loaded,
                     delivered=arm, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, loaded: 0 * U}
