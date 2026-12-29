"""R-HSA-1449597. Use the adipocyte context of PMID 17515613
(Akt2, Ser1650 in study numbering, increased actin association).
At fixed retained GLUT4 and receptor input vary AKT2 and compare
RAB11B motor occupancy and GLUT4 exposure. Loaded counts as one
vesicle and one marked motor. Count one phosphate through both
marked states and one ATP hydrolysis per effective transport event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l06_insr import retained
from runs.contributions.l08_trarg1 import mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_c2cd5 import akt2
from runs.contributions.l11_rab11b import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AktMotor(Component):
    source = (
        "Choose a limiting case where only marked motor supports this "
        "mobilization route and unmarked motor remains for other cargo. "
        "Borrow RalGAP 1 T unit marking and 2 T effective dephosphorylation "
        "with buffered phosphatases. Use 1 T unit loading and transit "
        "as for cortical pigment. One representative mark per motor."
    )
    kinase: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * motor * atp,
                 per_cycle=[move(1, motor, ready), move(1, atp, adp)])
    reset = cycle(rate=off * ready, per_cycle=[move(1, ready, motor), form(1, pi)])
    load = cycle(rate=capture * ready * stored,
                 per_cycle=[move(1, stored, loaded), spend(1, ready)])
    arrive = cycle(rate=transit * loaded * track * atp,
                   per_cycle=[move(1, loaded, mobile), form(1, ready), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


ready = cell.stock(cytosol, "akt2_phospho_myo5a", U)
loaded = cell.stock(cytosol, "phospho_myo5a_glut4", U)
parts: tuple[Component, ...] = (
    AktMotor(kinase=akt2, motor=free, ready=ready, stored=retained, loaded=loaded,
             mobile=mobile, track=filament, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=ready).named("phospho_myo5a_access"),
)
start: dict[Stock, Quantity] = {ready: 0 * U, loaded: 0 * U}
