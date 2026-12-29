"""The NPM1:AP-2alpha corepressor silences MYBL2, the source of B-MYB.

Reactome R-HSA-8869566 (release 99): MYBL2 gene expression is
repressed by the complex of NPM1 and the TFAP2A homodimer. Liu et
al. 2007 (EMBO Rep 8:394, PMID 17318229), retinoic acid induced
differentiation: nucleophosmin is an AP2alpha-binding
transcriptional corepressor, the complex reaches retinoic acid
responsive promoters through the AP-2alpha consensus sequence and
engages histone deacetylases, and knocking nucleophosmin down
relieves the repression. No occupancy, fold change or rate is given.

The second target of a complex that had none. l07_npm1_tfap2a built
the NPM1:AP-2alpha complex and noted that recruitment to a repressed
promoter was not built for want of a target; l04_hspd1_npm1 gave it
the HSPD1 promoter and this file gives it the MYBL2 promoter, the
other gene the event names. Free MYBL2 (l07_lin54) had no source:
it was a pulse that the MuvB assembly at the CCNB2 CHR and the ZMYM2
contact of l09_zmym2 drew on.

Reused stocks. The repressor is the complex of l07_npm1_tfap2a, with
its one policy there. The product is the free MYBL2 of l07_lin54,
whose one policy is in l09_zmym2. Shared ribosomes carry the
translation.

Model. Supply 0.001 U of MYBL2 promoter equivalents, the background
locus weight. The vacant promoter is productive at the l04_mnt
completion share, one complex silences it, and both return on
release. The message decays through the shared route and is
translated into free MYBL2.

What changes. B-MYB supply now falls when AP-2alpha and NPM1 are
both present, and neither alone represses. Downstream, free MYBL2
joins the MuvB core on the NF-Y-primed CCNB2 promoter to make the
MMB complex, the state that templates CCNB2 message, so cyclin B2,
the Golgi cyclin pool and GM130 phosphorylation all follow this
promoter; ZMYM2 competes for the same free MYBL2 and the DREAM
pocket competes for the same MuvB-bound promoter. Sum vacant and
silenced for the promoter.

Assumed. One complex per promoter with the 1/(U T) encounter and 2 T
residence of the other AP-2alpha contacts, and the MYBL2 promoter
treated as one of the AP-2alpha consensus elements of the paper,
which it does not name. The silenced promoter writes nothing, an
upper bound on the measured relief. Deacetylase engagement is inside
the silencing and retinoic acid is not represented, as in
l07_npm1_tfap2a. A source needs a loss, so a first-order loss of
free MYBL2 is added with its owner in l07_lin54; the cell had none,
and at 10 T it is the value other free nuclear factors use.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_lin54 import myb
from runs.contributions.l07_npm1_tfap2a import held as corepressor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Mybl2Silencing(PromoterBinding):
    source = (
        "R-HSA-8869566; PMID 17318229: the NPM1:AP-2alpha complex "
        "represses at AP-2alpha elements. One complex per promoter. "
        "Borrow the open-dependent 1/(U T) encounter and 2 T residence "
        "of the other AP-2alpha contacts."
    )


class Mybl2Output(MNTTemplate):
    source = (
        "PMID 17318229, direction only: knocking nucleophosmin down "
        "relieves the repression. The vacant promoter takes the l04_mnt "
        "completion share and the silenced one writes nothing."
    )


vacant, silenced = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "mybl2_promoter", "mybl2_promoter_tfap2a_npm1",
))
message, inactive, engaged = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "mybl2_mrna", "mybl2_inactive_mrna", "mybl2_ribosomes",
))
# The corepressor complex keeps its one policy in l07_npm1_tfap2a and
# free MYBL2 its own in l09_zmym2; this module only adds to that pool,
# and its balancing loss sits with its owner in l07_lin54. Every stock
# declared here is drawn by one component.
parts: tuple[Component, ...] = (
    Mybl2Silencing(free=corepressor, vacant=vacant, bound=silenced, opened=ac.opened,
                   closed=ac.closed).named("l04_mybl2_npm1_silencing"),
    Mybl2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=vacant, message=message).named("l04_mybl2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_mybl2_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=myb).named("l04_translate_mybl2"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, silenced: 0 * U, **{s: 0 * U for s in cytosolic_states},
}
