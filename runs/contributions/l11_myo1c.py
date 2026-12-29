"""A RalA-dependent motor route into the existing GLUT4 tethered cohort.

Supply assembled MYO1C-CALM1 in an adipocyte pulse. RalA bound to motor
is unavailable to the GAP or bulk exocyst recruitment until released.
Count this form once in RalA and motor totals. Existing fusion consumes
the same tethered GLUT4 and returns the same exocyst capacity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l08_ralgps1 import active
from runs.contributions.l08_trarg1 import mobile, held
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
        "Track and motor retained. Reuse RalGAP and RalGPS1 allocation."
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
                    per_cycle=[move(1, cargo, bound), spend(1, site),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


motor = cell.stock(cytosol, "myo1c_calm1", U)
engaged = cell.stock(cytosol, "myo1c_calm1_rala_gtp", U)
route = CorticalDelivery(ral=active, motor=motor, complexed=engaged, cargo=mobile,
                         site=free, bound=held, actin=filament, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(motor, 0 * U / T, source="No replenishment of the optional motor pulse.")
loss = degradation(motor, 0.1 / T, source="Assume free lifetime of ten binding intervals.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {motor: 0 * U, engaged: 0 * U}
