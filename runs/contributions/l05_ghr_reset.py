"""OmniPath P18031/P10912, PMID 12907755, R-HSA-1169192.
Model direct PTP1B action on the accessible tail cohort supplied
in l09_socs2. Track only its Y487 mark from the Reactome multisite
substrate. Do not infer an isolated-site kinetic preference or
reset of other receptor sites, JAK2 or SHP2.

Compare CRL5 commitment and INSR reuse at fixed receptor pulses
as ER contact increases. Count GHR through free, SOCS2-bound,
tagged, PTP1B-bound and reset. Bound tails still carry phosphate.
One Pi on reset. The occupied phosphatase cannot reset INSR.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_socs2 import ghr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ptpn1 import active, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GrowthReceptorReset(Component):
    source = (
        "Assume transient ER contact with an unoccupied surface "
        "tail. Suggested encounter 1/(U T) as for SOCS2 capture, "
        "off by default. Borrow 0.5/T escape from SOCS2 and 1/T "
        "chemistry at unit loading from l11_ptpn1. Restrict to "
        "free non-S50-marked sites. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    contact = parameter(0 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=contact * enzyme * tail,
                 per_cycle=[move(1, tail, held), spend(1, enzyme)])
    off = cycle(rate=escape * held, per_cycle=[move(1, held, tail), form(1, enzyme)])
    release = cycle(rate=hydrolysis * held,
                    per_cycle=[move(1, held, reset), form(1, enzyme), form(1, pi)], publish_extent=True)


held = cell.stock(cytosol, "ptpn1_ghr_py487", U)
reset = cell.stock(cytosol, "surface_ghr_y487_reset", U)
route = GrowthReceptorReset(enzyme=active, tail=ghr, held=held, reset=reset, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, Access(pool=ghr).named("ghr_py487_access"), Access(pool=held).named("ptpn1_ghr_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, reset: 0 * U}
