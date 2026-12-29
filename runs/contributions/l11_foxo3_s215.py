"""MK5 marks cytosolic FOXO3 at Ser215 and the marked form enters the nucleus.

With FOXO3 held on YWHAZ in the cytosol vary active MK5 and compare the
exported pair, nuclear pSer215 FOXO3, the shared MIR34B/C primary RNA
feeding miR-34b and miR-34c on MYC and NOTCH1 messages, and available
FOXO3 for CAT, CAV1 and SMAD partners after the mark is removed. Count
FOXO3 once across exported, marked, locus-bound and available forms.
Each mark uses one ATP and returns one phosphate at reset. Without
active MK5 nothing changes. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l05_mir34_loci as mir, transcription as tx
from runs.contributions.l04_foxo3 import bound, foxo3, ywhaz
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_mk5 import mk5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Foxo3Ser215(Component):
    source = (
        "R-HSA-5687126 with the MK5 phosphorylation step of the same "
        "pathway, Q8IW41 on O43524. "
        "PMID 21329882 MK5 phosphorylates FOXO3a at Ser215, promotes "
        "its nuclear localization and induces miR-34b/c, which lowers "
        "MYC, in human colorectal cell lines. PMID 21329875 and "
        "PMID 22800433 event references. The substrate here is the "
        "cytosolic FOXO3:YWHAZ pair of l04_foxo3. Marking frees the "
        "14-3-3 unit, returned to the nuclear pool as that module's "
        "own release does. Assume 1/(U² T) transfer at unit kinase and "
        "ATP as for the HSPB1 site, 1/T import of the marked form with "
        "the carrier lumped, and a 0.2/T lumped nuclear phosphatase "
        "that returns it to available FOXO3. AKT site status during "
        "the mark is not resolved. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    reset = parameter(0.2 / T, nonnegative=True)
    mark = cycle(
        rate=activity * kinase * pair * atp,
        per_cycle=[spend(1, pair), form(1, outside), form(1, carrier), move(1, atp, adp)],
        publish_extent=True,
    )
    enter = flow(source=outside, target=inside, rate=entry * outside, publish_total=True)
    clear = cycle(rate=reset * inside, per_cycle=[move(1, inside, available), form(1, pi)],
                  publish_extent=True)


class Mir34Foxo3Site(PromoterBinding):
    source = (
        "R-HSA-5687113, PMID 21329882 FOXO3a occupies the MIR34B/C "
        "promoter. Borrow open chromatin gating, 1/(U T) association "
        "and 2 T residence. One factor at a time on the shared locus "
        "with p53 and TAp73, no cooperativity assigned."
    )


class Mir34Foxo3Primary(mir.m.MNTTemplate):
    source = "PMID 21329882. Occupied locus shares background Pol II output like the p53 state."


vacant, _, primary = mir.loci["bc"]
outside = cell.stock(cytosol, "foxo3_ps215", U)
inside = cell.stock(nucleus, "foxo3_ps215", U)
occupied = cell.stock(nucleus, "mir34bc_foxo3_ps215", U)
parts: tuple[Component, ...] = (
    Foxo3Ser215(kinase=mk5, pair=bound, carrier=ywhaz, outside=outside, inside=inside,
                available=foxo3, atp=atp_c, adp=adp_c, pi=phosphate_c).named("l11b_mk5_foxo3_s215"),
    Access(pool=inside).named("l11b_nuclear_foxo3_ps215_access"),
    Mir34Foxo3Site(free=inside, vacant=vacant, bound=occupied, opened=ac.opened,
                   closed=ac.closed).named("l11b_foxo3_ps215_mir34bc"),
    Mir34Foxo3Primary(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=occupied, message=primary).named("l11b_mir34bc_foxo3_primary"),
)
start: dict[Stock, Quantity] = {outside: 0 * U, inside: 0 * U, occupied: 0 * U}
