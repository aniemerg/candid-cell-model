"""R-HSA-8864989. An AP-2alpha dimer on the TGFA promoter feeds cargo.

Wang, Shin and Kudlow 1997 (PMID 9162057, human MDA468 mammary
carcinoma cells; footprinting, mutagenesis, competition, antibody
and cotransfection) place an AP-2 site at -121 to -128 of the human
TGF-alpha promoter, inside a 43 bp element needed for maximal
expression. The element raised a heterologous promoter up to 11-fold
in those cells. That is a reporter ratio, not a rate here.

Use the existing AP-2alpha homodimer of l07_tfap2a. One dimer holds
one supplied promoter site and gives it a Pol II completion share.
The dimer held here is lost to the RB1 and CDH1 footprint and to
KCTD15 and SUMO handling. The message is translated at SEC61, leaves
the ER through shared COPII capacity and leaves the Golgi into the
existing post-Golgi TGF-alpha pool of l09_rnf25. That pool was a
fixed synthetic unit. It now has a supply that follows AP-2alpha, so
Naked2 loading, protection of Naked2 from RNF25 tagging and
basolateral arrivals respond to it.

Conditional on AP-2alpha, which starts absent. The site is 0.1% of
the 1 U background locus weight, as for the CDH1 footprint of the
same epithelial cohort, and is inert without the dimer. Compare 0
and 0.1 U/T AP-2alpha supply and follow free Naked2 and arrivals.

Membrane insertion of the precursor is taken through the soluble
SEC61 route. Glycosylation, palmitoylation and ectodomain release
are not assigned. The unidentified factor on the proximal half of
the element is absorbed in the fixed output weight. No output
without the dimer is added, so the starting unit of cargo stands in
for basal expression.

Count two AP-2alpha per occupied site and one chain per cargo unit
through SEC61, ER, coat, transit and Golgi. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, l11_copii as coat, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_tfap2a import dimer
from runs.contributions.l09_rnf25 import cargo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Ap2Site(PromoterBinding):
    source = (
        "PMID 9162057. One dimer per site. Borrow the open-dependent "
        "1/(U T) capture and 2 T residence of E2F-scale occupancy."
    )


class TgfaOutput(MNTTemplate):
    source = (
        "PMID 9162057. Borrow the l04_mnt completion share for occupied "
        "sites, with rapid processing and export. No basal share added."
    )


class TgfaEntry(entry.LuminalTransit):
    source = (
        "Borrow unit SEC61 capture and 1 T transit from l06_secretory. "
        "Signal removal, insertion and folding are implicit."
    )


class GolgiExit(coat.SurfaceDelivery):
    source = (
        "Borrow the 0.5/T Golgi dispatch of l11_copii for exit into "
        "post-Golgi carriers. Surface arrival stays with the Naked2 "
        "escort of l09_rnf25."
    )


vacant, bound = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "tgfa_promoter_vacant", "tgfa_tfap2a_dimer",
))
message, inactive, busy, er, loaded, outbound, golgi = cytosolic = tuple(
    cell.stock(cytosol, "tgfa_" + stage, U)
    for stage in ("message", "inactive_message", "sec61", "er", "copii", "outbound", "golgi")
)
# The dimer, SEC61 sites, ribosomes and COPII capacity each already have
# one policy with their owners. The post-Golgi pool is drawn only by the
# Naked2 escort. Every stock declared here is drawn by one component.
parts: tuple[Component, ...] = (
    Ap2Site(free=dimer, vacant=vacant, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l07b_tgfa_ap2_binding"),
    # Dimer release and the CITED2 and p300 dock (l07_cited2_ap2) both
    # draw on the occupied site. Its one policy sits here with the owner.
    Access(pool=bound).named("l07b_tgfa_ap2_bound_access"),
    # The bare dimer here and the DEK-bound dimer (l04_dek_tfap2a) both draw the vacant site.
    Access(pool=vacant).named("l07b_tgfa_vacant_access"),
    TgfaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=message).named("l07b_tgfa_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_tgfa_message_decay"),
    TgfaEntry(template=message, channel=entry.site, ribosome=entry.free, complex_=busy,
              lumen=er).named("l07b_tgfa_sec61_entry"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l07b_tgfa_er_exit"),
    GolgiExit(arrived=golgi, exposed=cargo).named("l07b_tgfa_golgi_exit"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, bound: 0 * U, **{s: 0 * U for s in cytosolic},
}
