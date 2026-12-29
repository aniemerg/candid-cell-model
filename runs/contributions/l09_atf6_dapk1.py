"""GP-P18850-0010508. ATF6 with C/EBP-beta makes DAPK1, which frees Beclin 1.

The annotation cites PMID 28747345 (2017, abstract read), where ORMDL3
in mouse B cells is linked to an ATF6-Beclin 1 route without a defined
step. The step used here is better supported. PMID 22699507 (Gade et al.
2012, abstract read): processed ATF6 pairs with C/EBP-beta and is needed
for DAPK1 expression, and cells lacking either fail to raise autophagy
after interferon-gamma. PMID 19180116 (Zalckvar et al. 2009, abstract
read): DAPK phosphorylates Beclin 1 on Thr119 in its BH3 domain, which
releases it from BCL-XL and induces autophagy.

Nuclear ATF6 (l07_atf6) and the C/EBP-beta LAP form (l04_cebpb) now
occupy one DAPK1 element, and only the double state is transcribed. The
message uses the shared polymerase share and ribosomes. DAPK1 then
spends ATP to release the BCL2-held Beclin 1-ATG14 complex of l09_cisd2
back to the unprimed pool, where ULK1 primes it for PI3P and the
autophagosome steps or AMBRA1 holds it. The element also takes ATF6 from
the XBP1 gene.

Supply reduced ATF6, CEBPB message and a BCL2-held Beclin cohort, vary
ATF6 and compare DAPK1, released Beclin and primed sites. Count two ATF6
N termini and one C/EBP-beta per active element. All of these inputs
start at zero, so the default cell is unchanged. Implemented, not
executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_cebpb import products as cebpb
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_atf6 import active as atf6
from runs.contributions.l07_srebp1_release import LdlrBinding
from runs.contributions.l09_beclin import site as unprimed
from runs.contributions.l09_cisd2 import held, pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CebpbDocking(PromoterBinding):
    source = (
        "PMID 22699507. C/EBP-beta is needed for basal and induced DAPK1. "
        "Borrow the open-dependent 1/(U T) capture and 2 T residence used "
        "at XBP1. The ERK1/2 phosphorylation of C/EBP-beta that the paper "
        "requires is assumed present."
    )


class Atf6Docking(LdlrBinding):
    source = (
        "PMID 22699507. Assume ATF6 joins as a dimer after C/EBP-beta with "
        "the capture and residence borrowed for XBP1 in l07_atf6. The "
        "order is an assumption."
    )


class DapkOutput(MNTTemplate):
    source = "Direction from PMID 22699507. Borrow the l04_mnt completion share per active element."


class BeclinRelease(Component):
    source = (
        "PMID 19180116 for the site and release, shown with BCL-XL. Assume "
        "the BCL2 pool of l09_cisd2 behaves alike, 1/(U U T) at unit DAPK1 "
        "and ATP as for ULK1 priming, and fast loss of the Thr119 phosphate "
        "after release. That leaves out its block on rebinding, so the "
        "effect may be low. Calcium-calmodulin control of DAPK1 is absorbed "
        "in the rate."
    )
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=activity * kinase * held * atp,
                    per_cycle=[move(1, held, released), form(1, anchor), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


vacant, primed, bound = (cell.stock(nucleus, "dapk1_" + key, U) for key in (
    "cre_vacant", "cre_cebpb", "cre_cebpb_atf6_pair"))
message, inactive, engaged, dapk1 = (cell.stock(cytosol, key, U) for key in (
    "dapk1_message", "dapk1_inactive_message", "dapk1_ribosomes", "active_dapk1"))
parts: tuple[Component, ...] = (
    CebpbDocking(free=cebpb["lap"], vacant=vacant, bound=primed, opened=ac.opened,
                 closed=ac.closed).named("l09_dapk1_cebpb_binding"),
    Atf6Docking(factor=atf6, site=primed, bound=bound).named("l09_dapk1_atf6_binding"),
    Access(pool=primed).named("l09_dapk1_cre_cebpb_access"),
    DapkOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("l09_dapk1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_dapk1_message_decay"),
    # P53355 is 1430 residues, about 160 kDa, on the 35.9 kDa at 1/T convention of l04_cebpa.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=dapk1,
                   turnover=(35.9 / 160) / T).named("l09_dapk1_translation"),
    degradation(dapk1, 0.1 / T, source="Assume a 10 T lifetime. No measured value was found."),
    BeclinRelease(kinase=dapk1, held=held, anchor=pair, released=unprimed, atp=atp_c, adp=adp_c,
                  pi=phosphate_c).named("l09_dapk1_beclin_release"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (primed, bound, message, inactive, engaged, dapk1)},
}
