"""R-HSA-9616105. EGR1 on the CDK5R1 gene supplies p35 for active CDK5.

Harada 2001 (PMID 11331872, PC12 cells) reports that NGF gives
strong, sustained expression of p35, the neuron-specific activator
of Cdk5, that ERK does this through induction of Egr1, and that the
induced Cdk5 activity is required for NGF-induced neurite
outgrowth. Nikolic 1996 (PMID 8846918, cortical cultures) finds
cdk5/p35 activity rising through neurogenesis and required for
neurite outgrowth. The abstracts give no promoter occupancy, rate
or fold. Direct binding of the gene is the Reactome reading.

The cell had active CDK5:p35 (l01_dcx) only as an optional supply
with nothing behind it, and mobile nuclear EGR1 (l09_midn) with no
neuronal target. Join them. One mobile EGR1 binds a supplied
CDK5R1 element. The occupied element gives p35 message, and that
message adds to the one existing supply of assembled kinase. No
second source is made. The supply absorbs p35 translation,
myristoylation and pairing with CDK5, with the catalytic subunit
taken as in excess, as it is where p35 is the regulated partner.

So an EGR1 pulse now raises active CDK5:p35 after the delay of
message and delivery, and it decays at the kinase's existing 10 T
loss once EGR1 is gone. The kinase's clients see it: DCX release
from tracks, tau priming, WAVE1, NDEL1, ezrin, LMTK2, GRIN2B and
the PER2 and CLOCK marks.

EGR1 is the partner that limits. Each occupied element withholds
one EGR1 from midnolin delivery to the proteasome, from its own
gene, the NAB2 promoter, the EP300 reporter, TRIB1, the TF region,
TPH1, the VGF GSG element and the RRAD element.

NAB2 closes the loop (R-HSA-9616367, added later than the rest of
this file). One free NAB2 of l07_nab2 masks an EGR1-occupied CDK5R1
element, and a masked element templates nothing, so p35 supply and
active CDK5 fall with the delay of NAB2's own expression. The mask
keeps both the EGR1 and the element, so masking withholds that EGR1
from everything above rather than returning it. Harada 2001 is the
only reference the event carries and its abstract does not mention
NAB2, so the identity of CDK5R1 as a NAB2-repressed EGR1 target
rests on the Reactome annotation. The mechanism itself is measured
elsewhere: Svaren 1998 (PMID 9774344) and Swirnoff 1998 (PMID
9418898) show NAB corepressors binding the conserved R1 domain of
Egr1 and repressing Egr target promoters without blocking DNA
binding or nuclear localisation, and Kumbrink 2010 (PMID 20506119)
that activation by each EGR is repressed by NAB2. Because EGR1 also
induces NAB2 at its own promoter, this is the same negative feedback
loop reaching a second target: an EGR1 pulse raises p35 first and
then damps it as NAB2 accumulates. The same free NAB2 is shared with
the NAB2 site itself, the EGR2 sites there and the EP300 reporter,
so a large CDK5R1 cohort spreads the corepressor thinner.

Assumed. One EGR1 per element and one NAB2 per masked element. The
0.001 U message midpoint and the 0.1 U/T ceiling, which gives at
most 1 U kinase at its 0.1/T loss, are illustrative. Masked
elements give no output at all, an upper bound on repression.
NAB1 masking here is still unknown, not zero. Calpain cleavage of
p35 to p25 is not represented.

Conditional on a neuronal nucleus: the element starts at zero, so
EGR1 induced in other cells makes no p35. Supply 0.001 U and
compare active kinase and released DCX with and without an EGR1
pulse, and again with and without the NAB2 route, which separates
stopping supply from repressing it. Count one EGR1 and one element
per occupied state, and one extra NAB2 per masked state. The kinase
keeps one supply and one loss. Implemented and parsed only, not run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l01_dcx as neuron, l07_nab2 as n2, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nab1 import EGRMask
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_midn import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class EgrSite(PromoterBinding):
    source = (
        "R-HSA-9616105, PMID 11331872. One EGR1 per element. Borrow the "
        "open-dependent 1/(U T) capture and 2 T residence that "
        "l04_egr1_auto uses for EGR1 at its own gene."
    )


class P35Output(MNTTemplate):
    source = "PMID 11331872, direction only. Borrow the l04_mnt completion share per occupied element."


class Cdk5r1Mask(EGRMask):
    source = (
        "R-HSA-9616367. One effective NAB2 per EGR1-occupied CDK5R1 element. "
        "Match the l04_nab1 and l07_nab2 masks, 1/(U T) with 2 T residence. "
        "The masked element keeps its EGR1, following PMID 9418898, where Nab "
        "repression does not block DNA binding, and gives no output."
    )


class P35Delivery(Component):
    source = (
        "Lump p35 translation and pairing with CDK5 into the existing "
        "l01_dcx supply. Assume a 0.001 U message midpoint and at most "
        "0.1 U assembled kinase/T. Ribosome use is absorbed here."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.1 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, bound, masked = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "cdk5r1_egr_site_vacant", "cdk5r1_egr_site_egr1", "cdk5r1_egr_site_nab2",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "cdk5r1_message", "cdk5r1_inactive_message",
))
supply, = (p for p in neuron.parts if isinstance(p, pt.Synthesis) and p.protein.key == neuron.kinase.key)
# Mobile EGR1 has its one policy in l09_midn and free NAB2 its one in
# l07_nab2. Of the stocks declared here only the EGR1-occupied element has
# two spenders, release and masking, so it is the one that takes a policy.
# No other control acts on the kinase supply.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=bound).named("l07b_cdk5r1_occupied_access"),
    EgrSite(free=mobile, vacant=vacant, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l07b_cdk5r1_egr1_binding"),
    Cdk5r1Mask(repressor=n2.chain, exposed=bound, masked=masked).named("l07b_cdk5r1_nab2_mask"),
    P35Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message).named("l07b_cdk5r1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_cdk5r1_message_decay"),
    P35Delivery(message=message, supply=supply.produce).named("l07b_cdk5r1_induced_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*sites, *cytosolic)}
