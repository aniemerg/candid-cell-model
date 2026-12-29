"""A RalA-dependent motor route into the existing GLUT4 tethered cohort.

Supply assembled MYO1C-CALM1 in an adipocyte pulse. RalA bound to motor
is unavailable to the GAP or bulk exocyst recruitment until released.
Count engaged once in RalA and motor totals. Locked holds RalA,
GLUT4 and exocyst. Local kinase holds one activating phosphate. Existing fusion consumes
the same tethered GLUT4 and returns the same exocyst capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l08_ralgps1 import active
from runs.contributions.l08_trarg1 import mobile, held
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_optn_tbk1 import tbk1
from runs.contributions.l06_insr import active as signal
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalDelivery(Component):
    source = (
        "Reactome R-HSA-2316349 inferred from mouse, PMID 17765682 "
        "adipocyte RalA-Myo1c-exocyst dependence. Assume one RalA per "
        "assembled motor, stable light chains, permissive calcium, "
        "1 T residence and encounter at unit partner. At unit inputs "
        "match basal exocyst capture with one effective ATP per delivery "
        "and assume two such hazards as the mobile cargo access limit. "
        "Track retained, motor released on RalA handoff to Exo84. Reuse RalGAP and RalGPS1 allocation."
    )
    ral: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(cargo, capacity=limit * cargo, grant=proportional)
    engage = cycle(rate=binding * ral * motor,
                   per_cycle=[move(1, motor, complexed), spend(1, ral)])
    leave = cycle(rate=release * complexed,
                  per_cycle=[move(1, complexed, motor), form(1, ral)])
    deliver = cycle(rate=activity * complexed * cargo * site * actin * atp,
                    per_cycle=[move(1, cargo, bound), spend(1, site), move(1, complexed, motor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


class Exo84Release(Component):
    source = (
        "Q8IYI6 PMID 28325821 insulin-stimulated 3T3-L1 adipocytes. "
        "Assume surface INSR reports permissive local TBK1 activation, "
        "one ATP per activating mark and rapid phosphatase reset of one "
        "effective Exo84 mark upon RalA release. Keep the tether competent "
        "for existing SNARE fusion. Assume 1 T activation and catalytic "
        "scales at unit stocks, 2 T kinase reset and slower basal escape "
        "over 5 T. Compare GLUT4 fusion with fixed motor and varying TBK1."
    )
    receptor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    locked: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    ral: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    catalysis = parameter(1 / (U * U * T), nonnegative=True)
    slow = parameter(0.2 / T, nonnegative=True)
    prime = cycle(rate=activation * receptor * kinase * atp,
                  per_cycle=[move(1, kinase, local), move(1, atp, adp)])
    retire = cycle(rate=reset * local, per_cycle=[move(1, local, kinase), form(1, pi)])
    unlock = cycle(rate=catalysis * local * locked * atp,
                   per_cycle=[move(1, locked, tethered), form(1, ral), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    basal = cycle(rate=slow * locked, per_cycle=[move(1, locked, tethered), form(1, ral)])


local = cell.stock(cytosol, "cortical_active_tbk1", U)
locked = cell.stock(cytosol, "rala_exo84_exocyst_glut4", U)
motor = cell.stock(cytosol, "myo1c_calm1", U)
engaged = cell.stock(cytosol, "myo1c_calm1_rala_gtp", U)
route = CorticalDelivery(ral=active, motor=motor, complexed=engaged, cargo=mobile,
                         site=free, bound=locked, actin=filament, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(motor, 0 * U / T, source="No replenishment of the optional motor pulse.")
loss = degradation(motor, 0.1 / T, source="Assume free lifetime of ten binding intervals.")
parts: tuple[Component, ...] = (route, supply, loss,
    Access(pool=engaged).named("myo1c_handoff_access"),
    Access(pool=locked).named("exo84_release_access"),
    Exo84Release(receptor=signal, kinase=tbk1, local=local, locked=locked, tethered=held, ral=active,
                 atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {motor: 0 * U, engaged: 0 * U, locked: 0 * U, local: 0 * U}
