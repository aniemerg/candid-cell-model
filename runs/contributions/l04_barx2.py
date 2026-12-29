"""Q9UMQ3, PMID 27144473. Borrow myoblast TCF/LEF-dependent
Barx2 recruitment and subsequent beta-catenin recruitment for
an optional human myogenic pulse. Assume BARX2 leaves on handoff
and GRIP1 is permissive. Retain existing CHD8 sensitivity and
transcription rate. No parallel AXIN2 locus.

At matched TLE and nuclear CTNNB1 compare responding sites and Axin
supply with varying BARX2. Include held in site and BARX2 balances.
Without CTNNB1 an occupied intermediate cannot make message.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_axin2 as ax
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class BarxRecruitment(Component):
    source = "Assume twice direct 1/(U T) capture at BARX2-occupied sites."
    held: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    k = parameter(2 / (U * T), nonnegative=True)
    recruit = cycle(rate=k * held * beta,
                    per_cycle=[move(1, held, ready), spend(1, beta), form(1, factor)],
                    publish_extent=True)


free = cell.stock(nucleus, "available_barx2", U)
held = cell.stock(nucleus, "axin2_tcf_barx2", U)
parts: tuple[Component, ...] = (
    ax.BetaTemplate(free=free, vacant=ax.vacant, bound=held, opened=ac.opened,
                    closed=ac.closed).named("barx2_axin2"),
    RemodelerAccess(pool=held).named("barx2_axin2_access"),
    BarxRecruitment(held=held, beta=ax.beta, factor=free, ready=ax.responding),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
