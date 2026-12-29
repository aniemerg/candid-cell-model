"""R-HSA-5635860 and PMID 20956384. Select GLI3 in a ciliated
developmental cohort. Transfer mammalian SUFU recruitment and
SMO-dependent dissociation to the existing GLI3 activator route.
Assume an organized tip. No assignment of transport to KIF7.

Compare GLI3-CBP occupancy and GLI2 retention at fixed SUFU and
different ciliary SMO levels. Replace direct GLI3 tip preload with
mobile input. Count both complexes in SUFU and GLI3 balances and
follow returned SUFU into GLI1 retention.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_gli2_ift import (
    Gli2Retention, Gli2Transit, sufu, cilium, slots, motor, atp_c, adp_c,
    phosphate_c, smo, occupied,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_stk36 import gli3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Gli3Transit(Gli2Transit):
    source = (
        "Borrow GLI2 train launch at 1/T with unit inputs and one "
        "effective ATP per trip. Assume 1/(U T) SMO-dependent split "
        "and rapid SUFU return before GLI3 marking."
    )


mobile = cell.stock(cytosol, "cytosolic_full_length_gli3", U)
basal = cell.stock(cytosol, "sufu_gli3", U)
distal = cell.stock(cilium, "tip_sufu_gli3", U)
parts: tuple[Component, ...] = (
    Gli2Retention(first=sufu, second=mobile, pair=basal).named("gli3_retention"),
    Access(pool=basal).named("sufu_gli3_access"),
    # SMO-dependent split and KIF7 docking (l02_kif7_sufu) both draw on the tip complex.
    Access(pool=distal).named("tip_sufu_gli3_access"),
    Gli3Transit(basal=basal, distal=distal, capacity=slots, motor=motor,
                atp=atp_c, adp=adp_c, pi=phosphate_c, free=smo, engaged=occupied,
                released=gli3, inhibitor=sufu),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, basal, distal)}
