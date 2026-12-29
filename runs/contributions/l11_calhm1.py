"""Compare external ATP and P2X1 occupancy during a depolarized pulse.

Treat P2X1 as an optional reporter in the same synthetic membrane.
Count external free and bound ATP, including three ATP per opened or
desensitized P2X1. Compare availability to the intracellular Na/K pump.
No additional ATP hydrolysis accompanies passive channel permeation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PurineRelease(Component):
    source = (
        "Q8IU99 RHEA:75687 PMID 23467090. PMID 29681531 mouse taste "
        "cell evidence supports the rapidly gating CALHM1/3 heteromer. "
        "Count preassembled functional pores at fixed extracellular "
        "calcium during maintained depolarization. Assume continued "
        "outward ATP drive, rapid opening in 0.25 T and 1 T mean open "
        "residence. Ignore other permeants. Borrow P2X1 0.1/T unit "
        "permeation scale and assume 5/T access for opening and turnover."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    limit = parameter(5 / T, nonnegative=True)
    access = share(closed, capacity=limit * closed, grant=proportional)
    opening = parameter(4 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    activate = flow(source=closed, target=opened, rate=opening * closed)
    close = flow(source=opened, target=closed, rate=closure * opened)
    release = flow(source=inside, target=outside, rate=permeability * opened * inside, publish_total=True)


closed = cell.stock(cytosol, "surface_calhm1_calhm3_closed", U)
opened = cell.stock(cytosol, "surface_calhm1_calhm3_open", U)
route = PurineRelease(closed=closed, opened=opened, inside=atp_c, outside=atp)
supply = synthesis(closed, 0 * U / T, source="Optional preassembled channel pulse.")
loss = degradation(closed, 0.1 / T, source="Assume 10 T residence while closed, open state protected.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U}
