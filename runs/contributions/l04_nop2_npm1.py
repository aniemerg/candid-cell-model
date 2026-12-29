"""The NPM1:AP-2alpha corepressor silences NOP2 and lowers its supply.

Reactome R-HSA-8869560 (release 99): NOP2 gene expression is
repressed by the complex of NPM1 and the TFAP2A homodimer. Liu et
al. 2007 (EMBO Rep 8:394, PMID 17318229), retinoic acid induced
differentiation: nucleophosmin is an AP2alpha-binding transcriptional
corepressor, the complex reaches retinoic acid responsive promoters
through the AP-2alpha consensus sequence and engages histone
deacetylases there, and knocking nucleophosmin down relieves the
repression. No occupancy, fold change or rate is given.

The third target of this complex. l07_npm1_tfap2a built the
NPM1:AP-2alpha complex with no promoter to act on, and said so;
l04_hspd1_npm1 and l04_mybl2_npm1 gave it the HSPD1 and MYBL2
promoters. NOP2 is the third gene the event names.

How this one differs. HSPD1 and MYBL2 had no protein source at all,
so those genes supply them outright. Active NOP2 already has a steady
effective supply in l04_nop2, which stands for its transcription,
translation and nuclear arrival together. Rather than add a second
source for the same protein, this file makes that supply responsive:
the promoter's message raises it above its baseline, so silencing the
promoter returns the supply to baseline instead of switching it off.
What the fixed rate absorbs is therefore the basal, AP-2-independent
part, which the sources do not resolve.

Model. Supply 0.001 U of NOP2 promoter equivalents, the background
locus weight. The vacant promoter is productive at the l04_mnt
completion share, one complex silences it, and both return on
release. The message decays through the shared route, and a
saturating control adds at most another 0.1 U/T to the existing
supply, a doubling of its baseline, with a 0.001 U message midpoint.

What changes. With AP-2alpha and NPM1 both present the increment
collapses and free NOP2 falls to its basal level; either partner
alone leaves the promoter productive. Downstream, less free NOP2
means fewer early pre-28S particles captured before U8 recruitment,
so less m5C4447 methylation and less SAM drawn for it, and the
direct U8 docking route of l06_nop58_u8 keeps more substrate. Sum
vacant and silenced for the promoter.

Assumed. One complex per promoter with the 1/(U T) encounter and 2 T
residence of the other AP-2alpha contacts, and the NOP2 promoter
treated as one of the AP-2alpha consensus elements the paper
describes without naming. The doubling and the 0.001 U midpoint are
the delivery scale of l07_lxr_ugt1a3, not a measured induction. The
silenced promoter contributes nothing, an upper bound on the
measured relief. Deacetylase engagement is inside the silencing and
retinoic acid is not represented, as in l07_npm1_tfap2a.
Implemented without a run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_nop2 as nop, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_npm1_tfap2a import held as corepressor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Nop2Silencing(PromoterBinding):
    source = (
        "R-HSA-8869560; PMID 17318229: the NPM1:AP-2alpha complex "
        "represses at AP-2alpha elements. One complex per promoter. "
        "Borrow the open-dependent 1/(U T) encounter and 2 T residence "
        "of the other AP-2alpha contacts."
    )


class Nop2Output(MNTTemplate):
    source = (
        "PMID 17318229, direction only. The vacant promoter takes the "
        "l04_mnt completion share and the silenced one writes nothing."
    )


class Nop2Delivery(Component):
    source = (
        "Lump translation and nuclear arrival into the existing NOP2 "
        "supply of l04_nop2, which absorbs the basal part. Assume a "
        "0.001 U message midpoint and at most another 0.1 U/T, a "
        "doubling of that baseline, as l07_lxr_ugt1a3 does for UGT1A3. "
        "Not measured."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.1 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, silenced = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "nop2_promoter", "nop2_promoter_tfap2a_npm1",
))
message, inactive = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "nop2_mrna", "nop2_inactive_mrna",
))
# The one owner of NOP2 supply stays in l04_nop2; this module only
# makes it responsive. The corepressor complex keeps its one policy in
# l07_npm1_tfap2a. Every stock declared here is drawn by one component.
supply, = (p for p in nop.parts if isinstance(p, pt.Synthesis) and p.protein.key == nop.active.key)
parts: tuple[Component, ...] = (
    Nop2Silencing(free=corepressor, vacant=vacant, bound=silenced, opened=ac.opened,
                  closed=ac.closed).named("l04_nop2_npm1_silencing"),
    Nop2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=vacant, message=message).named("l04_nop2_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_nop2_message_decay"),
    Nop2Delivery(message=message, supply=supply.produce).named("l04_nop2_induced_delivery"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, silenced: 0 * U, **{s: 0 * U for s in cytosolic_states},
}
