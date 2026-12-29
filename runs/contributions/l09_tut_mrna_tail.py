"""TUT4 and TUT7 uridylate the short-tailed ALDH2 message and speed its LSM1-7 capture.

Reactome R-HSA-8941312 (release 99, Reaction, cytosol, inferred):
partially deadenylated mRNA + UTP -> uridylated mRNA + PPi, catalysed
by TUT4 or TUT7 (RHEA:14785). The pathway title is the zygotic decay
of maternal messages. The cited work is somatic: PMID 25480299
(TAIL-seq in cultured cells, purified enzymes) shows that TUT4/7 select
A-tails shorter than about 25 nt, that PABPC1 on longer tails opposes
them, that their depletion removes oligo-U tails and extends mRNA
half-lives, and that blocking decay factors accumulates uridylated
messages. Use that general route. No rate constant is taken from it.

The limiting input is the deadenylated message. Use the existing
inactive ALDH2 message, whose 12-residue tail is below the PABPC1
footprint, so PABPC1 protection needs no separate term. Sum active
TUT7 of l10_tut7 and the optional TUT4 of l06_lin28a as one retained
catalyst. The same enzymes serve pre-let-7 and histone messages, and
UTP is the shared cytosolic pool.

The next use is 5' decay: the marked message enters the LSM1-7 ring
state of l04_aldh2_decap ahead of DCP1A, DCP2 and XRN1. LSM1-7
preference for a 3' U tract is borrowed from the histone route in
l06_lsm1_histone (PMID 18172165). The 3' route for uridylated
messages (DIS3L2, exosome) has no pool here and is not resolved.

Compare, at equal short message, ring occupancy, decapping extent and
UTP draw as TUT7 varies. Implemented without execution. Illustrative,
not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l02_dolichol import ump
from runs.contributions.l04_aldh2_decap import capped
from runs.contributions.l04_dcp2 import lsm
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_lin28a import enzyme as tut4
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tut7 import active as tut7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailUridylation(Component):
    source = (
        "R-HSA-8941312, PMID 25480299. Assume a representative "
        "tail of two uridines per message, first addition limiting, "
        "at 1/(U² T) for unit enzyme and UTP as in the other TUT7 "
        "routes. Assume ring capture of the marked message at "
        "1/(U T), twice the 0.5/(U T) hazard of the unmarked one "
        "in l04_aldh2_decap. Both values are replaceable. The two "
        "uridines are returned as UMP at ring capture, ahead of "
        "XRN1 digestion, because the shared ALDH2 body chain "
        "counts only its 12 AMP. Metal and water buffered."
    )
    four: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    uridylate = cycle(rate=activity * (four + seven) * short * donor,
                      per_cycle=[move(1, short, marked), spend(2, donor), form(2, released)],
                      publish_extent=True)
    commit = cycle(rate=capture * marked * ring,
                   per_cycle=[spend(1, marked), spend(1, ring), form(1, capped), form(2, residue)],
                   publish_extent=True)


marked = cell.stock(cytosol, "oligouridylated_aldh2_inactive_mrna", U)
parts: tuple[Component, ...] = (
    TailUridylation(four=tut4, seven=tut7, short=tr.aldh2_inactive, marked=marked, donor=utp,
                    released=ppi, ring=lsm, capped=capped, residue=ump).named("l09b_tut_aldh2_tail"),
)
parts += (
    # The LSM1-7 ring route here and the DIS3L2 route of l09_dis3l2_tail both
    # draw on the marked message. One policy, here with its owner.
    Access(pool=marked).named("l09b_oligouridylated_aldh2_access"),
)
# Marked counts one short ALDH2 body with its cap, 12 A residues and two
# uridines. The inactive message, UTP and the LSM1-7 ring keep the
# policies already published for them.
start: dict[Stock, Quantity] = {marked: 0 * U}
