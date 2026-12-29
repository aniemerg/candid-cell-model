"""NUMB:ITCH tags SUFU-free GLI1, the exit that works with Hedgehog on.

Reactome R-HSA-5635864 after R-HSA-5635861 (release 99, cytosol, in
the Hedgehog on state pathway): NUMB:ITCH binds GLI1 without SUFU and
ITCH ubiquitinates it for the proteasome, through the PPXY and pSP
degron and not the degrons beta-TrCP reads. PMID 17115028, PMID
20818436 and PMID 16421275 are the cited work. No rate is reported.

l09_numb_itch_gli1 built the NUMB:ITCH pair and used it on the
PKA-marked GLI1:SUFU of the off state. Here the same pair captures
the free cytosolic GLI1 of l12_gli1, the form that otherwise shuttles
to the nucleus in l07_gli1_sufu. No PKA mark is needed, so this exit
stays open when SMO holds PKA and the beta-TrCP route is starved.
Same HECT order: one charged UBE2D loads ITCH and leaves as free
E2, and transfer releases tagged GLI1 with NUMB and ITCH.

Reuse competes at capture: an escaped GLI1 can still enter the
nucleus, be retained by SUFU or be marked by AMPK. The pair is
shared with the marked GLI1:SUFU route, so each lowers the other,
and NUMB and ITCH held here are withheld from NOTCH1 sorting and
ERBB4 docking. Silent without NUMB, ITCH and GLI1.

Compare nuclear GLI1 and its intron feedback at equal GLI1 supply
across NUMB and ITCH inputs, with SUFU absent. Count GLI1, NUMB and
ITCH in the held and thioester stocks and one ubiquitin from the
thioester on. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_arrdc1 import itch
from runs.contributions.l09_lnx1 import numb
from runs.contributions.l09_numb_itch_gli1 import pair
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l12_gli1 import client as gli1, tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NumbItchFreeGliTagging(Component):
    source = (
        "R-HSA-5635861 and R-HSA-5635864. Assumed, the values of the "
        "marked-pair route in l09_numb_itch_gli1 since no relative "
        "preference is reported: capture 1/(U T), escape 0.5/T, "
        "surrogate UBE2D loading 1/(U T), HECT transfer 1/T. One "
        "effective ubiquitin stands for an unresolved chain. NUMB "
        "and ITCH leave at transfer, where Reactome still holds them."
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
                           form(1, ligase)], publish_extent=True)


held = cell.stock(cytosol, "numb_itch_gli1", U)
thioester = cell.stock(cytosol, "ub_itch_numb_gli1", U)
parts: tuple[Component, ...] = (
    NumbItchFreeGliTagging(pair=pair, client=gli1, held=held, donor=charged, spent=e2,
                           thioester=thioester, tagged=tagged, adaptor=numb,
                           ligase=itch).named("l09_numb_itch_free_gli1_tagging"),
)
start: dict[Stock, Quantity] = {held: 0 * U, thioester: 0 * U}
