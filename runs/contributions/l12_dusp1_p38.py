"""Compare p38-dependent KHSRP marking at matched p38 input across
DUSP1 stabilization pulses. Count active, nuclear intermediate and
reset p38 with two, one and zero phosphates respectively. Keep the
cytosolic DUSP10 product separate from the nuclear intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_ksrp import active
from runs.contributions.l10_dusp9 import plain
from runs.contributions.l12_dusp1 import enzyme, stable, phosphate_c
from runs.nuclear_inventory import cell, nucleus


class NuclearP38Reset(Component):
    source = (
        "PMID 22991462 monocyte MKP-1 suppression of p38 signaling. "
        "Assume rapid shuttling of the alpha-dominant active cohort "
        "and rapid export after full reset. Borrow tyrosine-first order "
        "from DUSP10 as a hypothesis. Two 1 T steps at 1 U phosphatase "
        "match mean ERK2 reset time, with nuclear availability folded "
        "into low-substrate rates. Buffer water and phosphate exchange."
    )
    free: Stock = reads_amount(U)
    stabilized: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    first = parameter(1 / (U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    _enzyme = free + stabilized
    inactivate = cycle(rate=first * _enzyme * active,
                       per_cycle=[move(1, active, mono), form(1, pi)], publish_extent=True)
    complete = cycle(rate=second * _enzyme * mono,
                     per_cycle=[move(1, mono, reset), form(1, pi)], publish_extent=True)


mono = cell.stock(nucleus, "nuclear_pthr_p38", U)
parts: tuple[Component, ...] = (
    NuclearP38Reset(free=enzyme, stabilized=stable, active=active, mono=mono, reset=plain, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {mono: 0 * U}
