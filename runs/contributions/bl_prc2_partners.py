"""Optionally open the partner supply shared by both PRC2 variants.

Use runs.shared_cell.exchanging_partners() to make the pre-existing
common set reversible. By default the speed is zero and the original
surplus SUZ12 and RBBP7 cohorts do not enter the set. Do not add a
second initial amount for any subunit already counted in that set.

CPX-2320 and CPX-2329 share Q15022, Q16576, A6NHQ4 and O75530. The
rosters are inferred and leave the multiplicities open. Assume one
of each. PMID 29499137 supports SUZ12 contacts with RBBP4 and EPOP.
Transfer the scaffold contact to RBBP7 only as a paralog hypothesis.
See also doi:10.1038/s41467-025-68280-5 for EPOP in PRC2.1. These
are effective reservation steps. Neither the order nor an isolated
EED complex with these three other partners is established.

Allow free RBBP7 to return to histone binding and SUZ12 to compete for
PIAS2 or WDR77. The free EPOP stock is the one also used for re-entry
after PALI1 exchange. An EED has to come out of the original inventory
before it can complete a new set. No external EED input is implied.
Count EED once per free set or writer, including exchanged or held
forms. An EPOP displaced by PALI1 is free and is not also in that writer.
An EPOP reserved by the AEBP2 branch stays with its own cohort.

At 1/T speed the isolated dissociation scales in assembly order are
0.05, 0.1 and 0.25 U. All are assumptions. Scaling both directions
together preserves each isolated ratio. Allocation and competition can
change the net rates. This module does not itself write any histone mark.
"""
from cellmodel import Component, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_rbbp7 import reader
from runs.contributions.l07_suz12 import client
from runs.contributions.l07_suz12_pali1 import epop
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus, shared


class PartnerMixing(Component):
    source = __doc__
    suz12: Stock = reads_amount(U)
    rbbp7: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    eed: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    speed = parameter(0 / T, nonnegative=True)
    reference = parameter(1 * U, within=(0.001, 1000))
    capture = cycle(
        rate=1 * speed * suz12 * rbbp7 / reference,
        per_cycle=[spend(1, suz12), spend(1, rbbp7), form(1, pair)],
    )
    release = cycle(
        rate=0.05 * speed * pair,
        per_cycle=[spend(1, pair), form(1, suz12), form(1, rbbp7)],
    )
    load = cycle(
        rate=1 * speed * pair * accessory / reference,
        per_cycle=[move(1, pair, triple), spend(1, accessory)],
    )
    unload = cycle(
        rate=0.1 * speed * triple,
        per_cycle=[move(1, triple, pair), form(1, accessory)],
    )
    close = cycle(
        rate=1 * speed * triple * eed / reference,
        per_cycle=[move(1, triple, ready), spend(1, eed)],
        publish_extent=True,
    )
    open_set = cycle(
        rate=0.25 * speed * ready,
        per_cycle=[move(1, ready, triple), form(1, eed)],
        publish_extent=True,
    )


eed = cell.stock(nucleus, "free_eed", U)
pair = cell.stock(nucleus, "suz12_rbbp7", U)
triple = cell.stock(nucleus, "suz12_rbbp7_epop", U)
mixing = PartnerMixing(
    suz12=client, rbbp7=reader, accessory=epop, eed=eed,
    pair=pair, triple=triple, ready=shared,
).named("prc2_partner_mixing")
start = {eed: 0 * U, pair: 0 * U, triple: 0 * U}
parts = (
    mixing,
    Access(pool=pair).named("prc2_partner_pair_access"),
    Access(pool=triple).named("prc2_partner_triple_access"),
)
