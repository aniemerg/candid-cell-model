"""SH3D19 on endophilin A2 takes membrane SOS1 away from Ras exchange.

UPB-Q5HYK7-Q99961 (UniProtKB 2026_04, Q5HYK7 SUBUNIT). PMID 14551139
(Yam 2004, Blood 103:1445; human cell lines). EBP, now SH3D19, binds
the SH3 domain of EEN, now SH3GL1 or endophilin A2, through a PPERP
proline-rich motif. It binds EEN and the Ras exchange factor Sos at
the same time. Coexpressing EBP with EEN suppressed Ras-induced
transformation and Ras-mediated Elk-1 activation.

Measured: the two contacts, their coexistence and the direction of
the Ras effect when both proteins are present. Assumed: that the
suppression works by holding SOS1 in the three-part complex, away
from Ras. Because the effect was reported for coexpression, only
SH3D19 already on SH3GL1 captures SOS1 here. That order is a modeling
choice and not a mapped pathway.

What other routes see: held SOS1 is unavailable to NRAS, HRAS and
KRAS renewal, to the allosteric HRAS-GTP capture of l08_sos1 and to
EPS8L1, so Ras-GTP and MEK2 marking fall as SH3D19 and SH3GL1 rise
together. Held SH3GL1 is unavailable for pairing with SH3GL3 on
EPN3-coated pits (l11_sh3gl3). Both proteins are cytoplasmic. The
complex meets SOS1 at the membrane where l11_nras places it.

The same paper's recruitment of EBP into the nucleus concerns a
leukemia fusion protein and is outside ordinary physiology. SH3GL1
hepatocyte copies (1.05e5, PMID 35579278 EV2 Table 3 row 8473) and
half-lives (101.762 and 100.753 h, PMID 29449567 Data 2 row 4348)
are whole-cell, set no U and add no loss here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_nras import gef
from runs.contributions.l11_sh3gl3 import a2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExchangerHold(Component):
    source = (
        "PMID 14551139, qualitative. No affinities are reported in the "
        "abstract. Assumed: one SH3D19 per SH3GL1 and one SOS1 per "
        "pair, 1/(U T) encounters and 2 T residence at each step, the "
        "scales l11_sh3gl3 uses for endophilin pairing. Held SOS1 does "
        "no exchange and is not retired. Complete silence of held "
        "SOS1 is the limiting case of the reported suppression."
    )
    adaptor: Stock = reads_amount(U)
    endophilin: Stock = reads_amount(U)
    duo: Stock = reads_amount(U)
    exchanger: Stock = reads_amount(U)
    trio: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pair = cycle(
        rate=binding * adaptor * endophilin,
        per_cycle=[spend(1, adaptor), spend(1, endophilin), form(1, duo)],
    )
    unpair = cycle(
        rate=release * duo,
        per_cycle=[spend(1, duo), form(1, adaptor), form(1, endophilin)],
    )
    capture = cycle(
        rate=binding * duo * exchanger,
        per_cycle=[move(1, duo, trio), spend(1, exchanger)],
        publish_extent=True,
    )
    free = cycle(rate=release * trio, per_cycle=[move(1, trio, duo), form(1, exchanger)])


adaptor = cell.stock(cytosol, "free_sh3d19", U)
duo = cell.stock(cytosol, "sh3d19_sh3gl1", U)
trio = cell.stock(cytosol, "sh3d19_sh3gl1_sos1", U)
# Free SH3GL1 and membrane SOS1 keep the one policy each has with its owner
# or first user. The three new pools are drawn by this component alone.
parts: tuple[Component, ...] = (
    ExchangerHold(adaptor=adaptor, endophilin=a2, duo=duo, exchanger=gef,
                  trio=trio).named("l12b_sh3d19_sh3gl1_sos1_hold"),
)
# Compare Ras-GTP, MEK2 marking and endophilin pit capture at equal SOS1
# and Ras pulses as SH3D19 or SH3GL1 varies. Count duo and trio in the
# SH3D19 and SH3GL1 totals and trio in the SOS1 total. A closed SH3D19
# pulse, absent by default: unknown here, not zero.
start: dict[Stock, Quantity] = {adaptor: 0 * U, duo: 0 * U, trio: 0 * U}
