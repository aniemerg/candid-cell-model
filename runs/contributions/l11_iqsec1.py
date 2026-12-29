"""Optional alpha5-beta1 context for the shared beta1-tail cohort.

Supply GDP-bound ARF5 with the adhesion pulse. Unoccupied surface tails
can leave the talin/ICAP1 competition and return via endosomal Commander.
Include early and internal in the beta1 balance alongside tail, blocked and attached.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_commander import localized
from runs.contributions.l12_krit1 import tail
from runs.contributions.l11_vps8 import early, internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceExchange(Component):
    source = (
        "Q6DN90 row 870689 (IBA). PMC3438945, BRAG2 and ARF5 in "
        "clathrin-associated alpha5-beta1 uptake. Select ARF5 at the "
        "plasma membrane. Treat GDP/GTP as buffered, with an effective "
        "GAP reset. One T exchange at unit GEF, matched reset so half "
        "of the pulse can occupy the active state at steady supply."
    )
    gef: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    recruit = flow(source=gdp, target=gtp, rate=exchange * gef * gdp)
    reset = flow(source=gtp, target=gdp, rate=hydrolysis * gtp)


class IntegrinTraffic(Component):
    source = (
        "PMC3438945, alpha5-beta1 internalization. Assume all free tails "
        "in this comparison belong to alpha5-beta1 and bound tails are "
        "protected. Reuse l12_krit1 tail access. Assume the FAM21-dependent "
        "Commander pool of l08_commander sorts returning integrin. "
        "Borrow its synthetic sorting coefficient and set uptake to "
        "match return at 0.5 U active ARF5 and 0.25 U localized Commander."
    )
    active: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    sorter: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    return_rate = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=exposed, target=early, rate=uptake * active * exposed, publish_total=True)
    recycle = flow(source=internal, target=exposed, rate=return_rate * sorter * internal)


gef = cell.stock(cytosol, "pit_associated_iqsec1", U)
gdp = cell.stock(cytosol, "arf5_gdp", U)
gtp = cell.stock(cytosol, "surface_arf5_gtp", U)
activation = SurfaceExchange(gef=gef, gdp=gdp, gtp=gtp).named("iqsec1_surfaceexchange")
traffic = IntegrinTraffic(active=gtp, exposed=tail, early=early, internal=internal, sorter=localized)
supply = synthesis(gef, 0.1 * U / T, source="Net synthesis and recruitment balance loss at one U.")
loss = degradation(gef, 0.1 / T, source="Assumed 10 T functional lifetime, longer than exchange.")
parts: tuple[Component, ...] = (activation, traffic, supply, loss)
start: dict[Stock, Quantity] = {gef: 1 * U, gdp: 0 * U, gtp: 0 * U}
