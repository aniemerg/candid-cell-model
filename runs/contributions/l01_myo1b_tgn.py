"""MYO1B-assisted initiation of CI-MPR carrier formation.

PMID 21666684 supports MYO1B-dependent trans-Golgi actin foci and
tubulation in HeLa cells. Transfer to the AP1A CI-MPR subset as a
conditional route. Use already membrane-localized active motors with
bound light chains. Hepatocyte half-lives do not calibrate TGN dwell.

At fixed loaded platforms vary MYO1B and compare downstream dynamin
capture with Arp2/3 access. Each focus holds one polymer ACTB and one
motor. Each assisted bud transfers 52 existing cargo platforms and 48
triskelia to the common scission route, leaving all ARF1-GTP intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_ap1_uncoat import bound, lattice, budded, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotorContact(TransContact):
    source = "Assume 1/(U T) engagement and 2 T residence on an accessible TGN filament."


class CarrierStart(Component):
    source = (
        "Borrow AP1A bud rate at unit engaged MYO1B and ATP. Charge "
        "one effective ATP step per assisted initiation as a lower "
        "bound. Buffer water and release motor and footprint after work."
    )
    contact: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    bud: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter((1 / 52) / (U * U * U * T), nonnegative=True)
    initiate = cycle(rate=assembly * contact * cargo * coat * atp,
                     per_cycle=[move(1, contact, motor), form(1, polymer),
                                spend(52, cargo), spend(48, coat), form(1, bud),
                                move(1, atp, adp), form(1, pi)], publish_extent=True)


motor = cell.stock(cytosol, "tgn_available_myo1b", U)
focus = cell.stock(cytosol, "tgn_myo1b_actb", U)
parts: tuple[Component, ...] = (
    MotorContact(receptor=motor, sites=filament, occupied=focus).named("tgn_myo1b_contact"),
    CarrierStart(contact=focus, motor=motor, polymer=filament, cargo=bound, coat=lattice,
                 bud=budded, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=motor).named("tgn_myo1b_access"),
    Access(pool=focus).named("tgn_myo1b_actb_access"),
    synthesis(motor, 0 * U / T, source="Optional TGN MYO1B pulse."),
    degradation(motor, 0.05 / T, source="Borrow 20 T free motor lifetime from KIF5A."),
)
start: dict[Stock, Quantity] = {motor: 0 * U, focus: 0 * U}
