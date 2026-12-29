"""ZIC2 can suppress an assembled beta-catenin:TCF7L2 response.

O95409 PMID 21908606 supports ZIC2 binding to TCF4 and reduced
beta-catenin-dependent reporter activity without impaired DNA
association. Apply conditionally to the paired MYC enhancer model,
not as evidence of endogenous MYC specificity. Assume one exposed
TCF7L2 contact per end and require both ends productive. The first
ZIC2 is sufficient to silence, the second can delay recovery.

At fixed TBL, CTNNB1 and TCF7L2 vary ZIC2. Compare total looped
sites with MYC template delivery and downstream MAX pairing. All
three contact states retain two occupied ends and one MYC slot and
have identical opening hazard. Release one or two ZIC2 on opening
without stripping TCF7L2 from either enhancer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_tcf7l2_myc import held, loop, vacant
from runs.nuclear_inventory import cell, nucleus


class ZicMask(Component):
    source = "Assume independent 1/(U T) contacts, 2 T dwell and the shared 0.5/T loop exit."
    factor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    first = cycle(rate=2 * k * active * factor, per_cycle=[move(1, active, single), spend(1, factor)])
    second = cycle(rate=k * single * factor, per_cycle=[move(1, single, double), spend(1, factor)])
    lose = cycle(rate=2 * off * double, per_cycle=[move(1, double, single), form(1, factor)])
    recover = cycle(rate=off * single, per_cycle=[move(1, single, active), form(1, factor)])
    open_one = cycle(rate=exit_rate * single, per_cycle=[move(1, single, slot), form(2, ends), form(1, factor)])
    open_two = cycle(rate=exit_rate * double, per_cycle=[move(1, double, slot), form(2, ends), form(2, factor)])


factor, single, double = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_zic2", "myc_wnt_loop_one_zic2", "myc_wnt_loop_two_zic2",
))
parts: tuple[Component, ...] = (
    ZicMask(factor=factor, active=loop, single=single, double=double, ends=held, slot=vacant),
    *(RemodelerAccess(pool=s).named(f"zic2_access_{i}") for i, s in enumerate((*states, loop))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
