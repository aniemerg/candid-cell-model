"""NUMB-bound ITCH tags PKA-marked GLI1, a second exit beside beta-TrCP.

Reactome R-HSA-5610737 (release 99): NUMB:ITCH binds pS-GLI1:SUFU,
GLI1 contacting both NUMB and ITCH, and ITCH ubiquitinates GLI1 for
proteasomal loss. PMID 17115028 (cultured cells and cerebellar
granule cell progenitors): Numb recruits Itch to Gli1 and suppresses
Hedgehog output. PMID 20818436: Numb activates Itch, and the route
uses a PPXY and pSP degron apart from the degrons beta-TrCP reads.
How the two routes are coordinated is not known. No rate is given.

The cell had NUMB p72 (l09_lnx1), ITCH (l09_arrdc1) and the marked
pair of l09_gli1_pka, and no free NUMB:ITCH. Add that pair
(R-HSA-5610735). Only the pair captures marked GLI1:SUFU, which is
how the activation by NUMB enters. Then, in the HECT order used in
l09_numb_itch, one charged UBE2D loads ITCH and leaves as free E2,
and transfer releases tagged GLI1 to the stock, proteasome slot and
peptides of l12_gli1, with NUMB, ITCH and SUFU set free.

Which partner limits: both NUMB and ITCH start empty and are spent
one for one, so the scarcer sets the pair. NUMB held here is NUMB
not sorting NOTCH1 or JAM4. ITCH held here is ITCH not available to
arrestin-selected NOTCH1 or ERBB4 docking. Marked GLI1 taken here is
not captured by SCF-beta-TrCP, so the two exits compete for one
substrate, and SUFU returns to retain more GLI1. Silent without
NUMB, ITCH, cAMP-activated PKA, SUFU and GLI1.

Compare tagged GLI1, NOTCH1 sorting and beta-TrCP capture at equal
marked GLI1 as NUMB or ITCH varies. Count NUMB and ITCH in the pair,
held and thioester stocks, GLI1 and SUFU in the last two, and one
ubiquitin from the thioester on. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_gli1_sufu import sufu
from runs.contributions.l09_arrdc1 import itch
from runs.contributions.l09_gli1_pka import marked
from runs.contributions.l09_lnx1 import numb
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l12_gli1 import tagged
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NumbItchPairing(InhibitorBinding):
    source = (
        "R-HSA-5610735, PMID 20818436. Assumed one NUMB per ITCH, "
        "1/(U T) pairing and 2 T residence, the contact values "
        "used for both partners on NOTCH1 in l09_numb_itch."
    )


class NumbItchGliTagging(Component):
    source = (
        "R-HSA-5610737. Assumed, borrowed from l09_numb_itch: capture "
        "1/(U T), escape 0.5/T, surrogate UBE2D loading 1/(U T) and "
        "HECT transfer 1/T. One effective ubiquitin stands for an "
        "unresolved chain. Assume all three partners leave at "
        "transfer. Reactome's product still holds them."
    )
    pair: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * pair * client,
                 per_cycle=[spend(1, pair), spend(1, client), form(1, held)])
    leave = cycle(rate=escape * held,
                  per_cycle=[spend(1, held), form(1, pair), form(1, client)])
    load = cycle(rate=loading * held * donor,
                 per_cycle=[move(1, held, thioester), move(1, donor, spent)])
    tag = cycle(rate=transfer * thioester,
                per_cycle=[spend(1, thioester), form(1, tagged), form(1, adaptor),
                           form(1, ligase), form(1, partner)], publish_extent=True)


pair, held, thioester = states = tuple(cell.stock(cytosol, name, U) for name in (
    "numb_itch", "numb_itch_sufu_gli1_pka_marked", "ub_itch_numb_sufu_gli1_pka_marked",
))
parts: tuple[Component, ...] = (
    NumbItchPairing(inhibitor=numb, partner=itch, bound=pair).named("l09_numb_itch_pairing"),
    Access(pool=pair).named("l09_numb_itch_pair_access"),
    NumbItchGliTagging(pair=pair, client=marked, held=held, donor=charged, spent=e2,
                       thioester=thioester, tagged=tagged, adaptor=numb, ligase=itch,
                       partner=sufu).named("l09_numb_itch_gli1_tagging"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
