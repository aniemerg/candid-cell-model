"""R-HSA-8864381. An AP-2alpha dimer on the ESR1 promoter supplies receptor.

McPherson and Weigel 1999 (PMID 10497269, cloned human promoter in
ER-negative MDA-MB-231 cells) report high-affinity AP2 sites in the
untranslated leader of the ER-alpha gene and trans-activation by
AP2alpha and AP2gamma, rising with site affinity. No endogenous
rate, fold or occupancy is given.

Use the existing AP-2alpha homodimer of l07_tfap2a. TFAP2C is not in
the cell and is not added. One dimer holds one supplied promoter
site and gives it a Pol II completion share. The dimer held here is
lost to the CDH1 and TGFA footprints. The message is translated on
shared ribosomes into the unliganded cytosolic receptor of
l02_esr1_chaperone. That pool was a closed pulse. It now has one
maker, so HSP90 and p23 loading, estradiol capture, nuclear dimers
and the TFF1 cycle of l04_esr1 follow AP-2alpha when estradiol is
present. Without estradiol the new chains wait unliganded.

A made protein needs a loss. Add one first-order loss of unliganded
receptor here, since none existed. Chaperone-bound, liganded and
nuclear forms keep no loss, as before.

Conditional on AP-2alpha, which starts absent. The site is 0.1% of
the 1 U background locus weight, as for the CDH1 and TGFA footprints
of the same epithelial cohort, and is inert without the dimer.
Compare 0 and 0.1 U/T AP-2alpha supply at matched estradiol, HSP90
and p23. Follow unliganded receptor, nuclear dimers and TFF1 RNA.

Count two AP-2alpha per occupied site, one chain per unliganded
receptor and two chains per nuclear dimer. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_esr1_chaperone import receptor
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_tfap2a import dimer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Ap2LeaderSite(PromoterBinding):
    source = (
        "PMID 10497269. Collapse the leader sites into one footprint for "
        "one dimer. Borrow the open-dependent 1/(U T) capture and 2 T "
        "residence of E2F-scale occupancy."
    )


class Esr1Output(MNTTemplate):
    source = (
        "PMID 10497269. Borrow the l04_mnt completion share for occupied "
        "sites, with rapid processing and export. No basal share added."
    )


vacant, bound = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "esr1_promoter_vacant", "esr1_tfap2a_dimer",
))
message, inactive, engaged = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "esr1_message", "esr1_inactive_message", "esr1_ribosomes",
))
# The dimer and ribosomes already have one policy each. Unliganded
# receptor is now drawn by chaperone loading and by the loss below, so
# its one policy is added in its owner's file, l02_esr1_chaperone.
parts: tuple[Component, ...] = (
    Ap2LeaderSite(free=dimer, vacant=vacant, bound=bound, opened=ac.opened,
                  closed=ac.closed).named("l07b_esr1_ap2_binding"),
    # Dimer release and the CITED2 and p300 dock (l07_cited2_ap2) both
    # draw on the occupied site. Its one policy sits here with the owner.
    Access(pool=bound).named("l07b_esr1_ap2_bound_access"),
    Esr1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("l07b_esr1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_esr1_message_decay"),
    # The one maker of unliganded receptor. No effective synthesis beside it.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=receptor).named("l07b_translate_esr1"),
    pt.degradation(receptor, 0.05 / T, source=(
        "Assume a 20 T unliganded lifetime, as borrowed for other free "
        "regulators here. Hours are not mapped to T."
    )),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, bound: 0 * U, **{s: 0 * U for s in cytosolic},
}
