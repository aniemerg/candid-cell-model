"""Conditional effect only. Q96MC5 GO:0007026 IBA 848502 and
GO:0015630 IEA 621411. NCBI Gene 89927 lists predicted activity.
Neither establishes direct binding or an end-capping mechanism.
Start with an explicitly associated fraction and allow its effect to
wane. No assumption about recruitment from free protein.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, flow, parameter, reads_amount, reads_flow
from runs.contributions.l06_ift74 import traffic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransientProtection(Component):
    source = (
        "Assume a 4 T mean residence matching the reference polymer "
        "turnover time. At 1 U associated factor halve the disassembly "
        "hazard for an illustrative sensitivity comparison. Change only "
        "the existing shrink flux so free dimers, regrowth and IFT loading "
        "remain coupled without a second polymer inventory."
    )
    associated: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    shrink: Flow = reads_flow(U / T)
    departure = parameter(0.25 / T, nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    dissociate = flow(source=associated, target=released, rate=departure * associated)
    protect = control(target=shrink, replace=shrink.baseline / (1 + sensitivity * associated))


associated = cell.stock(cytosol, "bmerb1_cytoskeletal", U)
released = cell.stock(cytosol, "bmerb1_released", U)
protection = TransientProtection(associated=associated, released=released, shrink=traffic.shrink)
parts: tuple[Component, ...] = (protection,)
# Only supply preassociated factor with the polymer pulse.
start: dict[Stock, Quantity] = {associated: 0 * U, released: 0 * U}
