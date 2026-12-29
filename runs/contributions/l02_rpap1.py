"""Q9BWH6. RPAP1 escorts free RPB3 into the RPB3:RPB11 pair.

PMID 15282305 (Jeronimo 2004): RPAP1 copurifies with tagged human
RNA polymerase II, and shutting off its yeast homolog Ydr527wp
changes gene expression like loss of Rpb11. PMID 17643375 (Jeronimo
2007): the RPAPs sit between Pol II and chaperone or scaffolding
proteins. PMID 29661922 (Zeng 2018, yeast): Rba50, the same yeast
homolog, binds Rpb3, Gpn2 binds Rpb12, the two interact, and a
defect in either disrupts assembly of the Rpb3 subcomplex and of
Pol II. The client assignment is borrowed from yeast. No human
binding constant or rate is available.

Client. l04_polr2j pairs free POLR2C with POLR2J directly and
l05_gpn2 assumed RPAP1 permissive. Here a supplied RPAP1 cohort
reversibly holds free POLR2C, which is then outside its free loss,
and hands it to POLR2J to form the same pair, returning RPAP1. The
released pair is what the GPN2 branch and core capture read, so
Pol II assembly sets, GPN1 and GPN3 clients and nuclear polymerase
follow. Compare pair formation and delivered polymerase at matched
POLR2C when POLR2J is scarce, with and without RPAP1.

Assumed: the escort acts before pairing and leaves at pairing. The
Rba50 and Gpn2 contact is not represented. Assembly intermediates
are indexed under cytosol as in l04_polr2j although UniProt lists a
nuclear location for RPAP1. Supply is zero by default. Implemented
without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_polr2j import eleventh, pair, third
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rpb3Escort(Component):
    source = (
        "PMID 29661922 for the Rpb3 contact. Borrow the l04_polr2j "
        "occupancy scales: 2/(U T) capture, 2 T residence, and pairing "
        "with POLR2J at the same 2/(U T) as the direct route, so the "
        "escort adds protection, not speed. One POLR2C per RPAP1. "
        "RPAP1 is retained."
    )
    escort: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    hold = cycle(rate=capture * escort * client,
                 per_cycle=[move(1, escort, held), spend(1, client)])
    slip = cycle(rate=off * held,
                 per_cycle=[move(1, held, escort), form(1, client)])
    deliver = cycle(rate=pairing * held * partner,
                    per_cycle=[move(1, held, escort), spend(1, partner), form(1, paired)],
                    publish_extent=True)


rpap1, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_rpap1", "rpap1_polr2c",
))
parts: tuple[Component, ...] = (
    synthesis(rpap1, 0 * U / T, source="Optional RPAP1 cohort. Abundance not supplied."),
    degradation(rpap1, 0.05 / T, source="Borrow the 20 T free lifetime of POLR2C."),
    Access(pool=rpap1).named("l02b_free_rpap1_access"),
    Access(pool=held).named("l02b_rpap1_polr2c_access"),
    Rpb3Escort(escort=rpap1, client=third, held=held, partner=eleventh,
               paired=pair).named("l02b_rpap1_rpb3_escort"),
)
# Held counts one RPAP1 and one POLR2C. Each delivery adds one
# RPB3:RPB11 pair holding one POLR2C and one POLR2J.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
