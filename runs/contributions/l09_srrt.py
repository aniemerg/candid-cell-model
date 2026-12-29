"""Reversible retention of a capped RNA cohort upstream of PCIF1.

Q9BXP5 row 660525 (IDA), DOI 10.1038/nsmb.2720 reconstituted human
CBC–ARS2 and observed overlapping capped RNA targets. Test a dwell
hypothesis on the existing Am-first input. An RNA held for processing
must leave the complex before PCIF1 or export can access it. No claim
of specific inhibition or measured Am preference. Do not infer a
shared change to all transcripts from this optional cohort.

At matched CBC and cap pulses, compare with and without free SRRT.
Count both intermediates in the CBC and cap balances. Count only the
ternary intermediate alongside free SRRT. No synthesis or loss of
these preassembled binding factors over the short pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_pcif1 import am
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CapResidence(Component):
    source = (
        "Model one CBP20:CBP80 unit per cap and one SRRT per occupied "
        "complex. Assume ordered reversible assembly. Match each unit "
        "encounter and release hazard to l04_pcif1 export at 1/T."
    )
    cap: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * cap * cbc,
                 per_cycle=[spend(1, cap), spend(1, cbc), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, cap), form(1, cbc)])
    recruit = cycle(rate=recruitment * bound * factor,
                    per_cycle=[spend(1, bound), spend(1, factor), form(1, held)],
                    publish_extent=True)
    recycle = cycle(rate=recycling * held,
                    per_cycle=[spend(1, held), form(1, bound), form(1, factor)])


free = cell.stock(nucleus, "cbp20_cbp80", U)
srrt = cell.stock(nucleus, "free_srrt", U)
bound = cell.stock(nucleus, "cbc_am_cap", U)
held = cell.stock(nucleus, "srrt_cbc_am_cap", U)
residence = CapResidence(cap=am, cbc=free, bound=bound, factor=srrt, held=held)
parts: tuple[Component, ...] = (residence, Access(pool=bound).named("cbc_am_access"))
# Synthetic unit cohorts of free factors. Newly captured transcripts only.
start: dict[Stock, Quantity] = {free: 1 * U, srrt: 1 * U, bound: 0 * U, held: 0 * U}
