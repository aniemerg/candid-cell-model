"""R-HSA-8944104. The p53 arm of PTEN gene transcription.

Stambolic 2001 (PMID 11545734, primary and tumour lines with wild
type p53 and mouse fibroblasts; promoter deletion and mutation)
reports that p53 induction raises PTEN mRNA through a p53 binding
element directly upstream of the gene, and that a separate
p53-independent element controls constitutive expression. No fold,
rate or occupancy is given. The event's other references (PMID
16702404, 17873065, 18391013) put TLX with atrophin, HDAC3, HDAC5
and LSD1 on the promoter as a repressor.

The cell had PTEN message only as a supplied pulse, with no gene.
Add the one arm it can carry. A competent p53 set of l07_jup binds
a supplied upstream element and gives it a Pol II completion share.
The p53 held there is lost to the SFN promoter and to RNF38, MDM2,
PPIL2 and UBE4B handling of free sets. The induced message is
translated on shared ribosomes into the existing new PTEN of
l06_mir137, which FRK marking, STUB1 docking and PTEN
deubiquitination already draw on.

The induced message is kept as its own cohort with standard decay,
as l04_abca1_ppara does. The supplied PTEN message of l06_vapa is a
closed pulse that its miRNA comparisons hold at fixed total, so it
is not given a source or a loss here. Capture of the induced cohort
by those guides and by PTENP1 competition is unresolved and unknown,
not zero.

Conditional on p53, which starts absent. The element is 0.1% of the
1 U background locus weight, as for SFN, and is inert without p53.
The constitutive element is not represented: the supplied pulse
stands in for it. TLX, SALL4, MECOM, SNAI1, SNAI2, JUN, EGR1, PPARG,
ATF2, MAF1 and the Polycomb members listed are not assigned. Some
have stocks, but their action at this promoter is not given by the
sources read. They are unknown here, not zero. Total hepatocyte
CBX8 (PMID 35579278, EV2 Tab3 row 9223, 1.45e4 copies per cell) is
not used.

Count one element and one p53 set per occupied state and one chain
per completion. PTEN keeps its existing sinks and gains this one
further translation. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_mir137 import protein
from runs.contributions.l07_jup import p53
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class P53Element(PromoterBinding):
    source = (
        "PMID 11545734. One competent p53 set per upstream element. "
        "Borrow the open-dependent 1/(U T) capture and 2 T residence "
        "used for p53 at SFN."
    )


class InducedPtenOutput(MNTTemplate):
    source = (
        "PMID 11545734, direction only. Borrow the l04_mnt completion "
        "share per occupied element, with rapid processing and export."
    )


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "pten_p53_element_vacant", "pten_p53_element_bound",
))
message, inactive, engaged = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "pten_p53_induced_mrna", "pten_p53_inactive_mrna", "pten_p53_ribosomes",
))
# Free p53 sets and ribosomes each have one policy with their owners.
# Every stock declared here is drawn by one component.
parts: tuple[Component, ...] = (
    P53Element(free=p53, vacant=vacant, bound=bound, opened=ac.opened,
               closed=ac.closed).named("l07b_pten_p53_binding"),
    InducedPtenOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=bound, message=message).named("l07b_pten_p53_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_pten_p53_message_decay"),
    # A further translation of the same product from its own message. No effective supply.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=protein).named("l07b_translate_induced_pten"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, bound: 0 * U, **{s: 0 * U for s in cytosolic},
}
