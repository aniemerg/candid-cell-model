"""R-HSA-433672, mouse inference. Assume a supplied wrapped cohort
bearing H3K9me2 and H4K5/8/12/16ac. Retain K16ac for TIP5 recognition.
The K9 methyltransferase is unresolved, so H3K9me2 is an input.
Exchange one initial SL1-ready slot for each supplied promoter.
Recruit one available SIN3A complex as an HDAC1-bearing proxy on
NoRC. Pool three hydrolyses into one dwell with water buffered.

Compare SIN3A availability for DNA methylation and acetate return.
Count one promoter in substrate, held, licensed and downstream forms.
Only the occupied state holds SIN3A and NoRC. The local H4 cohort
excludes bulk histone sites. No new deacetylation during DNMT binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_norc as norc, l07_sin3a as sin
from runs.contributions.l07_sin3b import acetate
from runs.nuclear_inventory import cell, nucleus


class RdnaErasure(Component):
    source = "Assume unit encounter and three sequential SIN3A-scale removal intervals."
    enzyme: Stock = reads_amount(U)
    remodeler: Stock = reads_amount(U)
    wrapped: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * enzyme * remodeler * wrapped,
                 per_cycle=[move(1, wrapped, held), spend(1, enzyme), spend(1, remodeler)])
    erase = cycle(rate=sin.eraser.activity * (1 * U) * held / 3,
                  per_cycle=[move(1, held, licensed), form(1, enzyme), form(1, remodeler),
                             form(3, released)], publish_extent=True)


wrapped, held, licensed = (
    cell.stock(nucleus, n, U) for n in ("rdna_h4_ac4", "sin3_norc_rdna_h4", "rdna_h4k16_only")
)
parts: tuple[Component, ...] = (
    RdnaErasure(enzyme=sin.complex_free, remodeler=norc.active, wrapped=wrapped,
                held=held, licensed=licensed, released=acetate),
)
start: dict[Stock, Quantity] = {wrapped: 0 * U, held: 0 * U, licensed: 0 * U}
