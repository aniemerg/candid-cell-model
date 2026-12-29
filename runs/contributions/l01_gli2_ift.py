"""R-HSA-5610767. J Cell Biol 191:415, mammalian SUFU-GLI
recruitment and dissociation. Compare GLI1 output and cytosolic GLI1
retention with different IFT-B launch capacity. Both complexes count
toward SUFU and GLI2. Free GLI2 retains the existing PKD1L1 route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l07_gli1_sufu import sufu
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import slots, motor, atp_c, adp_c
from runs.contributions.l12_gpr161 import smo, occupied
from runs.contributions.l12_pkd1l1 import mobile, tip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gli2Retention(SkaPairing):
    source = "Match GLI1 and SUFU 1/(U T) capture and 2 T residence."


class Gli2Transit(Component):
    source = (
        "Borrow CPLANE launch law with immediate train and kinesin "
        "reuse, one effective ATP per trip. Assume basal transit "
        "and SMO-dependent separation at unit hazard with 1 U SMO. "
        "Fold rapid SUFU return into release. Ignore intact return "
        "during initial accumulation and assume permissive PKA."
    )
    basal: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    travel = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=travel * basal * capacity * motor * atp,
                  per_cycle=[move(1, basal, distal), move(1, atp, adp), form(1, pi)])
    split = cycle(rate=off * distal * (free + engaged),
                  per_cycle=[move(1, distal, released), form(1, inhibitor)], publish_extent=True)


basal = cell.stock(cytosol, "sufu_gli2", U)
distal = cell.stock(cilium, "tip_sufu_gli2", U)
parts: tuple[Component, ...] = (
    Gli2Retention(first=sufu, second=mobile, pair=basal),
    Access(pool=sufu).named("sufu_access"),
    Access(pool=mobile).named("cytosolic_gli2_access"),
    Access(pool=basal).named("sufu_gli2_access"),
    Gli2Transit(basal=basal, distal=distal, capacity=slots, motor=motor,
                atp=atp_c, adp=adp_c, pi=phosphate_c, free=smo, engaged=occupied,
                released=tip, inhibitor=sufu),
)
start: dict[Stock, Quantity] = {basal: 0 * U, distal: 0 * U}
