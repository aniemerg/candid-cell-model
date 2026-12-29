"""Single developmental skeletal muscle pulse with calcium-triggered RyR3.

Compare free calcium, RyR1 release and SERCA1 loading across RyR3
abundances under the same Cav1.1 trigger. Count four chains per ready,
open or spent tetramer. All discharge draws from the same SR store.
No independent voltage trigger or calcium production by the sensor.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_cav11 import pulse
from runs.contributions.l10_serca import stored
from runs.contributions.l11_ryr1 import RyanodineAssembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RyR3Assembly(RyanodineAssembly):
    source = "Q15413. Borrow RyR1 tetramer completion at 1/T from prepositioned chains."


class CalciumTrigger(Component):
    source = (
        "Q15413 RHEA:29671 and PMID 11500519 neonatal mouse muscle "
        "RyR3 amplification of RyR1 calcium release. Assume the same "
        "direction in a conditional human muscle cohort. Use bulk Ca "
        "as a local proxy with a nominal 0.5 U half-response and 2/T "
        "maximum opening. Borrow Cav1.1-linked RyR1 discharge and closure. "
        "Restrict to high initial store load and ignore reopening."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    opening = parameter(2 / T, nonnegative=True)
    half = parameter(0.5 * U)
    gate = flow(source=ready, target=opened, rate=opening * ready * ca / (ca + half))
    discharge = flow(source=lumen, target=ca, rate=pulse.discharge * opened * lumen, publish_total=True)
    close = flow(source=opened, target=spent, rate=pulse.closure * opened)


class ReadyAccess(Component):
    source = (
        "One published split for ready RyR3, which calcium gating here and "
        "FKBP12 capture in l12b_fkbp1a_ryr3 both draw on. Proportional "
        "grants under four pool turnovers per T, above the 2/T maximal "
        "opening plus capture at unit FKBP12. Illustrative. It binds only "
        "when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


subunits, ready, opened, spent = (
    cell.stock(cytosol, "sr_ryr3_" + name, U) for name in ("subunits", "ready", "open", "spent")
)
assembly = RyR3Assembly(subunits=subunits, available=ready)
route = CalciumTrigger(ready=ready, opened=opened, spent=spent, ca=calcium, lumen=stored)
parts: tuple[Component, ...] = (assembly, route, ReadyAccess(pool=ready).named("sr_ryr3_ready_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (subunits, ready, opened, spent)}
