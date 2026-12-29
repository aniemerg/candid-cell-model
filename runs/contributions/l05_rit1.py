"""Q92963 RHEA:19669. PMID 15632082 supports a neuronal Rit to
BRAF to ERK response in PC6 cells. Assume one BRAF captured per
supplied membrane RIT1-GTP and mutually exclusive KSR access. Use
a closed post-loading pulse. Hydrolysis releases GDP-bound RIT1
and one phosphate, returning any captured BRAF. Borrow NRAS 0.05/T
intrinsic rate, KSR binding and release at 1/T for unit partners,
and KSR dual transfer to a separate MEK1. Buffer water and protons.
Compare scaffold availability and ERK2 activation with fixed BRAF."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ksr1 import braf, substrate, mek1, atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c


class RitRelay(Component):
    source = __doc__
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    braf: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    reset = parameter(0.05 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * on * braf,
                 per_cycle=[move(1, on, bound), spend(1, braf)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, on), form(1, braf)])
    hydrolyze = cycle(rate=reset * on, per_cycle=[move(1, on, off), form(1, pi)])
    disengage = cycle(rate=reset * bound,
                      per_cycle=[move(1, bound, off), form(1, braf), form(1, pi)])
    transmit = cycle(rate=transfer * bound * free * atp,
                     per_cycle=[move(1, free, marked), move(2, atp, adp)],
                     publish_extent=True)


on = cell.stock(cytosol, "membrane_rit1_gtp", U)
off = cell.stock(cytosol, "membrane_rit1_gdp", U)
bound = cell.stock(cytosol, "rit1_gtp_braf", U)
reaction = RitRelay(
    on=on,
    off=off,
    bound=bound,
    braf=braf,
    pi=phosphate_c,
    free=substrate,
    marked=mek1,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=on).named("rit1_gtp_access"),
    Access(pool=bound).named("rit1_braf_access"),
)
start: dict[Stock, Quantity] = {
    on: 0 * U,
    off: 0 * U,
    bound: 0 * U,
}
