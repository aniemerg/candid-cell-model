"""A Notch coactivator complex drives PBX1, the HOX cofactor.

Reactome R-HSA-9021406 (release 99, nucleoplasm): the NOTCH3
coactivator complex binds the PBX1 gene promoter. Park et al. 2008
(Cancer Res 68:8852, PMID 18974129): Pbx1 was identified as a Notch3
target gene. The abstract gives the target relationship, not an
element, an occupancy, a fold change or a rate.

Reused stocks, nothing new. The activator is the NICD1:RBPJ:MAML1
ternary of l05_notch3, which carries its own sharing policy and which
the NOTCH3, HES1, HEY1, MYC and ACTA2 elements, the CDK8 module and
the NCOR displacement of l04_rbpj_ncor also draw on. NOTCH3's own
intracellular domain has no pool in this cell: the receptor is
modelled through its promoter and its message, so the NICD1 ternary
stands for the coactivator complex of the event, as it does for the
NOTCH2 and NOTCH4 domains in l04_acta2_notch. That substitution is
this module's, not the paper's.

How the supply is reached. Available PBX1 in l04_hoxa1 is an optional
nuclear partner pulse with a zero rate and a 20 T loss, drawn by
HOXA1 pairing, the PBX1:MEIS2 pair of l04_hoxa3 and the HOXB2 route.
Rather than add a second source for the same protein, this element
makes that supply responsive, as l04_nop2_npm1 and l04_abcg1_lxr do
for their enzymes: the message raises it above its baseline, and the
fixed rate keeps whatever Notch-independent supply there is.

Model. Supply 0.001 U of PBX1 promoter equivalents, the background
locus weight, inert without a released ternary. One ternary takes the
element with the open-chromatin gate, the occupied element takes the
l04_mnt completion share, the message decays through the shared route
and a saturating control adds at most another 0.05 U/T to the PBX1
supply, with a 0.001 U message midpoint.

What its output feeds. More PBX1 means more HOXA1:PBX1 and more
PBX1:MEIS2, so the HOXA3 and HOXB2 promoter states that need those
pairs rise, and the MEIS2 that l12b_klf4_meis2 also draws on is taken
faster. Each element occupied is one ternary withheld from the
NOTCH3, HES1, HEY1, MYC and ACTA2 elements, so this gene competes
with the rest of the Notch programme for the same complex. Sum the
vacant and occupied element.

Assumed. One ternary per element, the open-dependent 1/(U T)
encounter and 2 T residence used for other promoters, and the
0.05 U/T increment with a 0.001 U midpoint of the other delivery
controls: the target relationship is measured, none of these is. The
ovarian context of the paper is not represented and no claim is made
beyond the direction. Implemented without a run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_hoxa1 as cofactor, l05_notch3 as n, transcription as tx
from runs.contributions import translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Pbx1Element(PromoterBinding):
    source = (
        "R-HSA-9021406; PMID 18974129: Pbx1 is a Notch3 target gene. "
        "One coactivator complex per element. Borrow the open-dependent "
        "1/(U T) encounter and 2 T residence used for the other Notch "
        "elements in this cell. No measured affinity."
    )


class Pbx1Output(MNTTemplate):
    source = (
        "PMID 18974129, direction only. The occupied element takes the "
        "l04_mnt completion share, with processing and export implicit."
    )


class Pbx1Delivery(Component):
    source = (
        "Lump translation and nuclear arrival into the existing PBX1 "
        "supply of l04_hoxa1, which absorbs any Notch-independent part. "
        "Assume a 0.001 U message midpoint and at most another "
        "0.05 U/T, the scale of the other delivery controls here. Not "
        "measured."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.05 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, occupied = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "pbx1_promoter", "pbx1_promoter_nicd_rbpj_maml",
))
message, inactive = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "pbx1_induced_message", "pbx1_inactive_message",
))
# The one owner of PBX1 supply stays in l04_hoxa1, which also keeps the
# pool's policy; this module only makes the supply responsive. The
# ternary carries its own policy in l05_notch3. Every stock declared
# here is drawn by one component.
supply, = (p for p in cofactor.parts if isinstance(p, pt.Synthesis) and p.protein.key == cofactor.pbx.key)
parts: tuple[Component, ...] = (
    Pbx1Element(free=n.complexed, vacant=vacant, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l04_pbx1_notch_binding"),
    Pbx1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l04_pbx1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_pbx1_message_decay"),
    Pbx1Delivery(message=message, supply=supply.produce).named("l04_pbx1_induced_delivery"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, occupied: 0 * U, **{s: 0 * U for s in cytosolic_states},
}
