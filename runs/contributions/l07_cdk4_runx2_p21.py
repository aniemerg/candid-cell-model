"""R-HSA-9008412. The CDK site on RUNX2 puts it on the p21 promoter.

Measured. Pierce 2012 (PMID 21913213, J Cell Biochem, endothelial
cells) finds RUNX2 DNA binding to be glucose and cell cycle
regulated, that glucose stimulates RUNX2 phosphorylation together
with activation of its DNA binding, and that mutating the cdk
phosphorylation site in the C-terminal domain, S451A, reduces both
the phosphorylation and the DNA binding. Glucose also increased
RUNX2 localisation at focal subnuclear sites, coinciding with RUNX2
occupancy of the p21/CDKN1A promoter, which the paper describes as a
gene normally repressed by RUNX2. Expressing the S451A mutant
inhibited glucose-stimulated tube formation, wound healing and
proliferation. Reactome names cyclin D1 and CDK4 as the catalyst for
the event.

Not measured here: any rate or constant, how much the mark raises
affinity, and whether S451 is the only cdk site.

What is new. Nuclear RUNX2 now has three marks in this cell and this
is the third: l07_gsk3b_runx2 has GSK3B inhibiting it, and the AKT
mark added beside this one for R-HSA-8939963 raises its binding in
the runt domain and sends it to MMP13. This one is the C-terminal
cdk site. The kinase is the nuclear cyclin D1-CDK4 pair that
l05_ubtf already holds and that l10_ccnd3 imports for its own D3
localisation, and which so far only released FOXM1c and worked on
rDNA. One of those pairs spends one ATP to mark one nuclear RUNX2 at
S451, keeping the kinase, and the marked form then occupies the
shared CDKN1A promoter slot that l07_noc2l owns.

Occupancy is the repression. The paper reads RUNX2 at that promoter
as repressing it, so the occupied state templates nothing and the
slot it takes is one that the TAp63 route of l07_noc2l, the
RUNX3:SMAD3:SMAD4 route of l07_runx3_smad3_p21, the FOXO3 routes of
l07_foxo3_cdkn1a and l07_foxo3_smad3 and the AREBP route of
l07_znf692 all want. Less p21 message and less p21 protein follow,
and p21's own CDK inhibition with them. That is how this output feeds
a process already here: not by making something new, but by taking a
promoter slot away from four activators.

The glucose link is already in the cell, from the other side. The
same glucose Pierce measures gates the SCF-SKP2 docking on RUNX2,
which this slot's work for R-HSA-8939688 made conditional on AMPK and
cytosolic glucose, so raising glucose both protects RUNX2 from
clearance there and, by this route, would mark more of it, if the
kinase were itself glucose-gated. It is not: the glucose dependence
Pierce reports sits upstream of the cdk here and is unknown, not
zero. Saying so is the point of this paragraph; the two routes share
a measured input that only one of them currently reads.

Borrowed. The l06_cdh1_ck2 transfer, 1/(U T) at unit kinase with a
1 U ATP half response, as l07_gata2 and the AKT mark on RUNX2 use it,
with the shared l10_exchange adenylate pool. The l04_nkx28
open-dependent 1/(U T) capture and 2 T residence for the marked form
at the promoter, raised threefold as the AKT mark is, since the
measured effect of both marks is stronger DNA binding and neither
paper gives a ratio. The 10 T free-factor lifetime for the marked
form.

Assumed. One phosphate and one marked form, standing for S451. The
unmodified form is not given a contact at this promoter, unlike the
MMP13 element where both forms bind, because Pierce ties the
occupancy to the glucose-stimulated phosphorylation rather than
reporting residual binding for the mutant at that promoter. No
phosphatase is assigned, so the marked form carries a first-order
loss instead of returning. Whether the marked form is still an
SCF-SKP2 substrate is not resolved, so here it is not, which makes
this mark protective as well. The subnuclear focal localisation the
paper describes is not represented. The endothelial context is not
imposed on the cell.

Conditional on a nucleus with the kinase: nuclear cyclin D1-CDK4,
nuclear RUNX2 and the CDKN1A slot all start where their own modules
put them, so nothing is marked and the slot is untouched by default.
Compare marked RUNX2, the occupied CDKN1A slot, p21 message and
protein, and the TAp63 and RUNX3:SMAD occupancies at fixed RUNX2
across nuclear cyclin D1-CDK4, and again with the affinity gain set
to one, which separates the mark from the diversion. Count one RUNX2
and one phosphate per marked unit, one ADP per transfer, and one
RUNX2 and one slot per occupied state. The kinase is retained.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_noc2l as p
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_ubtf import active as cdk4
from runs.contributions.l06_cdh1_ck2 import atp_c, adp_c
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CdkSiteMark(Component):
    source = (
        "R-HSA-9008412, PMID 21913213: the cdk phosphorylation site in the "
        "RUNX2 C-terminal domain, S451, whose mutation reduces "
        "phosphorylation and DNA binding; cyclin D1-CDK4 is the catalyst "
        "Reactome names. One phosphate per RUNX2, kinase retained. Borrow "
        "the l06_cdh1_ck2 transfer, 1/(U T) at unit kinase with a 1 U ATP "
        "half response. No rate is reported for this pair."
    )
    kinase: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * kinase * before * atp / (1 * U + atp),
        per_cycle=[move(1, before, after), move(1, atp, adp)],
        publish_extent=True,
    )


class P21Repression(PromoterBinding):
    source = (
        "PMID 21913213: glucose-stimulated RUNX2 occupies the p21/CDKN1A "
        "promoter, a gene it normally represses, so an occupied slot "
        "templates nothing. One marked RUNX2 per slot. Borrow the l04_nkx28 "
        "open-dependent capture and 2 T residence, with association raised "
        "threefold for the marked form as in the AKT mark, the direction "
        "being measured and the ratio not."
    )


marked, occupied = states = tuple(cell.stock(nucleus, key, U) for key in (
    "runx2_cdk_ps451", "cdkn1a_runx2_ps451",
))
# Nuclear RUNX2 keeps its one policy in l09_runx2_skp2, the cyclin D1-CDK4
# pair is read and retained, the adenylate pool keeps its own with
# l10_exchange, and the shared CDKN1A slot keeps its one policy in l07_znf692.
# Of the stocks declared here the marked form has two spenders, promoter
# binding and loss, so it takes a policy; the occupied slot has one.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=marked).named("l07b_runx2_cdk_marked_access"),
    CdkSiteMark(kinase=cdk4, before=runx2, after=marked,
                atp=atp_c, adp=adp_c).named("l07b_runx2_cdk_mark"),
    P21Repression(free=marked, vacant=p.vacant, bound=occupied, opened=ac.opened,
                  closed=ac.closed, association=3 / (U * T)).named("l07b_cdkn1a_runx2_repression"),
    degradation(marked, 0.1 / T,
                source="Borrow the 10 T free-factor lifetime; no phosphatase is assigned."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
