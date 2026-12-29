"""Follow two NAT10 marks across A1 without duplicating pre-rRNA.

R-HSA-6790987 lists C1337 but calls the product C1377. Use human
C1337 and C1842 per doi:10.1038/s41467-026-74222-6. SNORD13 guides
C1842 only. Keep C1337 recognition implicit. Human ATP dependence
(PMC4276842) motivates borrowing l10_nat10's one ATP and acetyl-CoA
per transfer. Use pre-A1 residence as the opportunity window, an
assumption about timing. No claim of an obligatory cleavage effect.

Partition existing NAT10 reversibly into a nucleolar cohort, with
only free enzyme subject to loss. Compare 0 vs 1 U available SNORD13
at fixed acetyl donor. Follow site-specific labels after cleavage,
tRNA acetylation and donor use. Each site can be modified once per
particle. The two totals can overlap on the same RNA. Each label
before plus after cleavage represents one CoA released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l05_processome as ssu, l10_nat10 as nat
from runs.contributions.l04_fbll1 import vacant
from runs.nuclear_inventory import cell, nucleus


class RibosomalNat10(Component):
    source = (
        "R-HSA-6790987. Assume nucleolar entry at 0.25/T and return "
        "at 1/T, favoring the original pool. Borrow NAT10 saturation "
        "and unit-input turnover. Approximate fast SNORD13 exchange "
        "by a 1 U half-response. Assume 2/T enzyme access ceiling."
    )
    free: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    total: Stock = reads_amount(U)
    h34: Stock = reads_amount(U)
    h45: Stock = reads_amount(U)
    past34: Stock = reads_amount(U)
    past45: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    entry = parameter(0.25 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    recruit = flow(source=free, target=enzyme, rate=entry * free)
    leave = flow(source=enzyme, target=free, rate=exit_rate * enzyme)
    _a = vacant.of(total, h34)
    _b = vacant.of(total, h45) * guide / (guide + 1 * U)
    _rate = nat.reaction.capacity * enzyme * donor * atp / (nat.reaction.half + _a + _b)
    c1337 = cycle(
        rate=_rate * _a,
        per_cycle=[move(1, donor, coa), move(1, atp, adp), form(1, pi), form(1, h34)],
        publish_extent=True,
    )
    c1842 = cycle(
        rate=_rate * _b,
        per_cycle=[move(1, donor, coa), move(1, atp, adp), form(1, pi), form(1, h45)],
        publish_extent=True,
    )
    cut34 = flow(source=h34, target=past34, rate=ssu.processing.cleavage * h34)
    cut45 = flow(source=h45, target=past45, rate=ssu.processing.cleavage * h45)


enzyme, guide, h34, h45, past34, past45 = (
    cell.stock(nucleus, name, U) for name in (
        "nucleolar_nat10", "available_snord13", "pre_a1_ac4c1337",
        "pre_a1_ac4c1842", "past_a1_ac4c1337", "past_a1_ac4c1842",
    )
)
route = RibosomalNat10(free=nat.active, enzyme=enzyme, guide=guide, total=ssu.pre,
                       h34=h34, h45=h45, past34=past34, past45=past45,
                       donor=nat.acetyl_coa, coa=nat.coa, atp=nat.atp_c, adp=nat.adp_c,
                       pi=nat.phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {
    enzyme: 0 * U, guide: 1 * U, h34: 0 * U, h45: 0 * U, past34: 0 * U, past45: 0 * U,
}
