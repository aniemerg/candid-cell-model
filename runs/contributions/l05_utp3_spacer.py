"""Q9NQZ2 human SSU PMID 34516797, human UTP3-dependent
A0 processing PMC11381329. Resolve an optional A0 interval after
the pooled early cuts of l04_utpa, before pre-A1. Reuse nuclear
UTP3 delivered alongside MPP10. Interpret upstream material in
l04_utpa as pre-A0 fragments and l04_zcchc7 spacer as the residual
A1 piece for this subset. Count one additional A0 fragment per exit.

Assume an assisted route into the NGDN-containing pathway alongside
lumped maturation. UTP3 recruits permissive machinery and returns,
without assigning it nuclease activity. Vary KPNA3 delivery at
fixed NGDN and follow post-A1 release. One 18S and one large RNA
region per particle, one UTP3 per occupied state. Use 1 T capture
at unit factor and a 1 T delay as for UTP-A processing."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l05_utp3 import retained
from runs.contributions.l04_utpa import processed
from runs.contributions.l05_ngdn import pending
from runs.contributions.l09_turnover import Access


class Utp3Spacer(Component):
    source = __doc__
    occupied: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=association * processed * factor,
                   per_cycle=[move(1, processed, occupied), spend(1, factor)])
    excise = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, pending), form(1, factor), form(1, fragment)],
                   publish_extent=True)


occupied = cell.stock(nucleus, "utp3_engaged_before_a0", U)
fragment = cell.stock(nucleus, "utp3_a0_fragment", U)
reaction = Utp3Spacer(
    occupied=occupied,
    fragment=fragment,
    factor=retained,
    processed=processed,
    pending=pending,
)
parts: tuple[Component, ...] = (reaction, Access(pool=processed).named("utp3_a0_access"),)
start: dict[Stock, Quantity] = {
    occupied: 0 * U,
    fragment: 0 * U,
}
