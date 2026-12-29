"""MAR07154. PMID 18411268, human OAT10 in oocytes, nicotinate
uptake Km 22 µM and trans-stimulated urate uptake. Model 1:1
anion exchange at fixed acidic bath pH. No obligatory proton
movement inferred. Use NAPRT and URAT1 scale of 100 µM/U.

At fixed renal lumen urate compare NAPRT supply and GLUT9 return
as nicotinate rises. Include NAPRT consumption and riboside
cleavage when tracking the two nicotinate pools. Every net entry
exports one urate independently of URAT1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_naprt import nicotinate
from runs.contributions.l11_oat10 import carrier, internal, external, lactate, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NicotinateExchange(Component):
    source = (
        "Reserve the gross urate/lactate requests in l11_oat10 "
        "before assigning remaining 1/T capacity. Assume equal volumes, "
        "symmetric affinities and the same 558 µM urate midpoint."
    )
    sites: Stock = reads_amount(U)
    ui: Stock = reads_amount(U)
    uo: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    ku = parameter(5.58 * U, within=(0.001, 1000))
    kn = parameter(0.22 * U, within=(0.001, 1000))
    _a = ui / ku
    _b = uo / ku
    _c = li / (1 * U)
    _d = lo / (1 * U)
    _free = (1 + _a + _b + _c + _d + _a * _b + _c * _d) / ((1 + _a + _c) * (1 + _b + _d))
    _capacity = rate * sites * _free / (1 + _a + ni / kn) / (1 + _b + no / kn)
    enter = cycle(rate=_capacity * _a * no / kn,
                  per_cycle=[move(1, no, ni), move(1, ui, uo)], publish_extent=True)
    leave = cycle(rate=_capacity * _b * ni / kn,
                  per_cycle=[move(1, ni, no), move(1, uo, ui)], publish_extent=True)


bath = cell.stock(cytosol, "outside_nicotinate", U)
parts: tuple[Component, ...] = (
    NicotinateExchange(sites=carrier, ui=internal, uo=external, li=lactate, lo=outside,
                       ni=nicotinate, no=bath),
    Access(pool=nicotinate).named("cytosolic_nicotinate_access"),
)
start: dict[Stock, Quantity] = {bath: 0 * U}
