"""MAR03469. The DECR2 C20 turn supplies gamma-linolenoyl-CoA.
C18:3 (6,9,12) loses C2 to yield C16:3 (4,7,10). Compare acetyl
available to CRAT at fixed C16 input with or without condensation.
Reverse thiolysis returns only the keto intermediate, preserving
two CoA units across substrate and product sides.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_c26 import turn, px
from runs.contributions.l10_decr2_n6 import c18
from runs.nuclear_inventory import cell


class PeroxisomalCondensation(Component):
    source = (
        "Human-GEM 2.2 reversible thiolysis. Reuse l06_c26 dilute ACAA1 "
        "and HSD17B4 steps, retaining distal bonds. Assume a 100-fold "
        "kinetic bias toward cleavage at equal substrate amounts. No "
        "measured C16:3 equilibrium or reverse net synthesis inferred."
    )
    sites: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    reverse = parameter(0.01 / (U * U * T), nonnegative=True)
    condense = cycle(rate=reverse * sites * chain * acetyl,
                     per_cycle=[move(1, chain, keto), move(1, acetyl, free)], publish_extent=True)


c16 = cell.stock(px.peroxisome, "cis_4_7_10_hexadecatrienoyl_coa", U)
steps, intermediates = turn("18_3_n6", c18, c16)
back = PeroxisomalCondensation(sites=px.acaa1, chain=c16, acetyl=px.acetyl,
                                keto=intermediates[2], free=px.coa)
parts: tuple[Component, ...] = (*steps, back)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c16, *intermediates)}
