"""R-HSA-9928875, formation of the CCNA1:CDK1 complex. P78396 cyclin A1
is a second A-type cyclin, absent from this cell until now, while
l10_cak_cdk1_ccna supplies weakly paired cyclin A2-CDK1 and says the
pairing itself is not resolved there. This resolves the pairing for
cyclin A1 and commits it through the same CAK step.

What limits the step: free CDK1 (`mitotic_available_cdk1`, l06_ireb2)
and free CAK (l02_cdk4_release). Both are shared, so cyclin A1 draws on
the same CDK1 as cyclin A2 (l01_fmnl2) and cyclin B1 (l06_ireb2), and on
the same CAK as cyclin A2-CDK1 Thr161 (l10_cak_cdk1_ccna), CDK4 Thr172,
CDK2 priming and the TFIIH partition (l07_sf1_cak). How that affects the
next use of the product: every committed cyclin A1-CDK1 unit holds one
CDK1 that cyclin A2 and cyclin B1 cannot pair with, and each commitment
consumes one CAK turn and one ATP, so the mitotic pairs reach their own
active forms more slowly when cyclin A1 is supplied.

Cyclin A1 is germline and leukemia-restricted, so its supply is off by
default and nothing changes until a cohort is supplied. No substrate is
assigned to the active kinase yet, and the Thr14 and Tyr15 inhibitory
marks that l10_pkmyt1_ccna and l10_cdc25a_ccna apply to the cyclin A2
pair are left out for this one, not set to zero. Active cyclin A1-CDK1
retires by first-order loss absorbing APC/C-directed degradation.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cdk4_release import cak
from runs.contributions.l06_ireb2 import cdk
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cak_cdk1_ccna import TLoopCommitment
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CyclinAOnePairing(Component):
    source = (
        "Reactome R-HSA-9928875 counts one P78396 with one P06493. "
        "PMID 16007189 and PMID 19056339 are the event's references "
        "for the human complex; no association rate is reported in "
        "either, as recalled and not re-read here. Borrowed: the "
        "1/(U T) cyclin-CDK1 pairing of l06_ireb2 and l01_fmnl2. "
        "Assumed: the unphosphorylated pair falls apart at 2/T, the "
        "low-affinity escape used for the cyclin A2 pair in "
        "l10_cak_cdk1_ccna, and nuclear pairing with rapid exchange "
        "of the mitotic CDK1 pool between compartments, as that "
        "module assumes for the returned subunits."
    )
    cyclin: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=pairing * cyclin * kinase,
                 per_cycle=[spend(1, cyclin), move(1, kinase, pre)], publish_extent=True)


class OneLoopCommitment(TLoopCommitment):
    source = (
        "Borrow the cyclin A2 Thr161 law of l10_cak_cdk1_ccna "
        "unchanged: 1/(U U T) at unit CAK and ATP, 2/T dissociation "
        "of the uncommitted pair, one ATP per commitment, CAK "
        "retained. Assumed: cyclin A1 and cyclin A2 pairs are equally "
        "good CAK substrates, which no measurement here separates."
    )


# Owned here: free cyclin A1 and both pair states. Free CDK1, CAK, ATP
# and ADP keep their owners and their one policy each (the CDK1 share in
# l06_ireb2, free_cak_access in l07_sf1_cak, the exchange file).
cyclin, pre, ready = states = tuple(
    cell.stock(nucleus, label, U)
    for label in ("available_ccna1", "ccna1_cdk1_pre_t161", "active_ccna1_cdk1")
)
parts: tuple[Component, ...] = (
    CyclinAOnePairing(cyclin=cyclin, kinase=cdk, pre=pre).named("l06_ccna1_cdk1_pairing"),
    OneLoopCommitment(pre=pre, cak=cak, atp=atp_c, adp=adp_c, ready=ready, cyclin=cyclin,
                      kinase=cdk).named("l06_ccna1_cdk1_t161"),
    Access(pool=cyclin).named("l06_ccna1_free_access"),
    Access(pool=pre).named("l06_ccna1_cdk1_pre_t161_access"),
    synthesis(cyclin, 0 * U / T, source=(
        "Optional cyclin A1 cohort. Expression is restricted to germ "
        "cells and some leukemias, so this cell makes none by default. "
        "Unknown, not zero."
    )),
    degradation(cyclin, 0.1 / T, source="Assume 10 T free lifetime, as for free cyclin D2."),
    degradation(ready, 0.1 / T, source=(
        "Assume 10 T active lifetime, absorbing APC/C-directed loss, "
        "and retire both partners with it."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
