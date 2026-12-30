"""Supply the ERLIN1-ERLIN2 ring that the IP3R degradation route waits for.

CPX-7121 (Complex Portal, human, ECO:0000353) is ERLIN1 O75477(13) with
ERLIN2 O94905(13), a large ER membrane ring. Its references PMID 34572057,
19240031 and 41249155 and R-HSA-8866522 come from the packet. The one this
cell already stands on is PMID 19240031 (Pearce, Wormer, Wilkens,
Wojcikiewicz, J Biol Chem 2009 284:10433-10445): the SPFH1-SPFH2 complex,
now ERLIN1-ERLIN2, mediates the ER-associated degradation of IP3 receptors.

Why this is worth building. l09_erlin2 codes that whole route: an erlin
oligomer captures an open ITPR1 channel, silences it, hands it to RNF170
with one degradative package, and sends one subunit through VCP extraction
to the proteasome while three stay as residual material. Its own comparison
is Ca release and SERCA ATP use at varying erlin pulse. But
erlin1_erlin2_oligomers starts at 0 U and nothing supplies it, so the pulse
it asks to vary does not exist and the route cannot run at all. This module
assembles that pool from its two subunits.

Counting a 26-subunit ring. A rate law of order 26 would be meaningless, so
the subunits are counted in ring equivalents: one U of either subunit pool
is the thirteen copies one ring needs, and the two pools then pair one to
one. That is the convention this cell already uses for multi-subunit
assemblies, the complete subunit sets of l02_arp_sets and the pore-load
equivalents of l08_calhm3. Nothing is claimed about the order of subunit
addition or about partial rings.

Which component is limiting. Either subunit, and the ring needs both, so
the scarcer one caps it; both rest at 0 U with an optional ER supply, so a
run that wants the IP3R route supplies both. The packet gives an unusually
long measured ERLIN2 half-life, 323.89 and 288.17 h in two replicates
(PMID 29449567 Data 2 row 1507), with no ERLIN1 value. Hours are not
mapped to T here, and l09_erlin2 says the same about them, but the sense of
the measurement is used: these subunits are among the longest-lived
proteins in that dataset, so the loss assigned to free subunits is the
slowest this cell uses rather than the common 10 T.

What competing assembly draws from the same stock. In this cell, nothing
yet: no other component reads ERLIN1 or ERLIN2, and the homo-oligomers each
subunit can also form are not built, so they are unknown here rather than
excluded. The contested stock is the finished ring itself. l09_erlin2
spends one per captured channel and gives it back on abort or on tagging,
so at a fixed supply the ring is the capacity that open ITPR1 channels
queue for, and the RNF170 ligase and its ubiquitin package are the other
limits on the same route.

What the completed assembly does. It silences open ITPR1 by capture,
moving channels to the closed pool of l05_itpr1, and commits one subunit of
each captured tetramer to RNF170 ubiquitination, VCP extraction with ATP,
and the shared proteasome of l09_turnover. So supplying the ring lowers
Ca2+ release through ITPR1 and the SERCA ATP demand that follows it, and
adds one more client to the shared ubiquitin donor, the VCP motor and the
proteasome.

Values. Measured: the subunit identities and the 13:13 composition of
CPX-7121, physical interaction evidence, and the ERLIN2 half-lives above.
No assembly rate, ring abundance or ERLIN1 half-life was found. Borrowed:
the irreversible 0.5/(U T) pairing of l09_znt3_znt10, itself the initial
protomer depletion scale of l11_znt4, applied here to ring equivalents.
Assumed: 0.02/T loss for free subunits, a 50 T mean lifetime, the slowest
in this cell, chosen because the measured ERLIN2 half-life is about three
to eight times the proteins whose 10 T and 20 T scales this cell borrows
elsewhere; that transfer of a ratio, not of hours, is the replaceable part.
Also assumed: ring equivalents as above; irreversible assembly, with no
disassembly or subunit exchange, as this cell assumes for its other
oligomers; no sterol-dependent or INSIG arm of the erlins is built, which
is a separate event with its own owner, so it is unknown here, not zero.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_erlin2 import erlin
from runs.contributions.l09_znt3_znt10 import ProtomerPairing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingAssembly(ProtomerPairing):
    source = (
        "CPX-7121 with PMID 19240031. Both subunit pools are counted in "
        "ring equivalents, thirteen copies per U, so one of each makes one "
        "ring and no rate of order 26 is written. Borrow the l09_znt3_znt10 "
        "irreversible 0.5/(U T) pairing. Only the finished ring acts, as "
        "l09_erlin2 assumes for the oligomer it captures channels with."
    )


one, two = (cell.stock(cytosol, name, U) for name in ("er_erlin1_ring_sets", "er_erlin2_ring_sets"))
parts: tuple[Component, ...] = (
    RingAssembly(first=one, second=two, paired=erlin).named("l11_erlin1_erlin2_ring"),
    *(part for subunit, label in ((one, "erlin1"), (two, "erlin2")) for part in (
        synthesis(subunit, 0 * U / T, source="Optional ER " + label + " supply in ring equivalents."),
        degradation(subunit, 0.02 / T,
                    source="Assume a 50 T free lifetime, the slowest here, from the long "
                           "measured ERLIN2 half-life (PMID 29449567 Data 2 row 1507)."),
    )),
)
start: dict[Stock, Quantity] = {one: 0 * U, two: 0 * U}

parts = (*parts, *shared_draws(one, two))
