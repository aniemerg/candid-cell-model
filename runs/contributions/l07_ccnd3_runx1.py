"""R-HSA-8938867. Cyclin D3 takes RUNX1 out of the competent pool.

Measured. Peterson 2005 (PMID 16287839, MCB; yeast two-hybrid, in
vitro pull-down, in vivo co-immunoprecipitation and dose-response
reporter assays) finds cyclin D3 associating with AML1, that is
RUNX1, through the region between residues 213 and 289, and detects
RUNX1 interaction with the cyclin D family generally. Cyclin D3
negatively regulates RUNX1 transactivation in a dose-dependent way,
and the mechanism it reports is competition with CBFbeta for the
RUNX1 association, which lowers RUNX1's binding affinity for its
target DNA. Since RUNX1 transactivation induces cyclin D proteins,
the paper reads the association as a feedback loop on cell cycle
progression and differentiation.

Not measured here: any rate or constant, whether CDK4 is present in
the complex, and the relative strength of D1, D2 and D3.

What is new. The cell has nuclear RUNX1 with CBFbeta buffered into
the same pool, which is the convention l04_runx1_ep300 and
l07_runx3_ep300_ccnd1 already state: CBFB has no stock of its own.
From that free pool RUNX1 goes to EP300 (l04_runx1_ep300), to CREBBP
(l07_runx1_crebbp), to the NOTCH4 element (l05_runx1_notch4) and to
the SERPINB13 element (l04_serpinb13_runx1). The cell also has
nuclear cyclin D3 as the imported D3-CDK4 pair of l10_ccnd3, which
so far only released FOXM1c. Nothing connected them. Here one nuclear
cyclin D3 takes one free RUNX1 into a reversible pair.

Because CBFbeta is buffered into the free pool rather than tracked,
a RUNX1 in this pair is by construction no longer CBFbeta-partnered
and no longer DNA-competent, which is exactly what the measured
competition says, without needing a CBFbeta stock. The dose
dependence is the mass action itself.

What becomes limiting, and who sees it. Both partners, in opposite
directions. Free RUNX1 falls, so the EP300 and CREBBP pairs, the
NOTCH4 element and the SERPINB13 element all get less, and with them
NOTCH4 precursor and SERPINB13 message; the free-RUNX1 loss of
l05_runx1_notch4 also gets less, so sequestration protects as well
as inhibits. Nuclear cyclin D3-CDK4 falls, so the FOXM1c release and
RB phosphorylation route of l10_ccnd3 and l10_cdk4 slows, and so does
the nuclear loss there. That second direction is the part the event
question is about: forming the complex makes the cyclin limiting for
its own kinase work.

Borrowed. The l07_esbaf45 1/(U T) capture and 2 T residence, this
cell's standard pairing scale. Peterson 2005 measured the
interaction by several assays but reports no constant, so nothing
better is available.

Assumed. One cyclin D3 per RUNX1. The partner is the nuclear
D3-CDK4 pair because that is the only nuclear cyclin D3 this cell
has; the paper's reading is that the RUNX1 contact is a cyclin
function rather than a kinase one, so a free nuclear cyclin D3 pool
would be the better partner and is the first thing to replace. Taking
the pair also means that while RUNX1 holds a cyclin, that cyclin's
CDK4 is held too, which overstates the coupling. D1 and D2 are not
separated, although the paper detects the whole family; only D3 has
a stock here. The paired state is protected from both partners'
first-order losses over this pulse, an upper bound on its lifetime.
The feedback arm, RUNX1 inducing cyclin D, is not represented: the
nearest thing in the cell is RUNX3 at the CCND1 promoter in
l07_runx3_ep300_ccnd1, a different factor, so the loop stays open
here and is unknown, not zero.

Conditional on a nucleus with both: free RUNX1 needs its message and
translation, and nuclear cyclin D3 needs the cytosolic pair and
import, so both start at zero in their own modules and nothing is
sequestered by default. Compare free RUNX1, the pair, the EP300 and
CREBBP pairs, SERPINB13 message and FOXM1c release at fixed RUNX1
across a range of nuclear cyclin D3, which is the dose-response the
paper ran. Count one RUNX1 and one cyclin D3 per pair, both returned
on dissociation. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_runx1_notch4 import factor as runx1
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l10_ccnd3 import nuclear as cyclin
from runs.nuclear_inventory import cell, nucleus


class CyclinRunxContact(BAF45Binding):
    source = (
        "R-HSA-8938867, PMID 16287839: cyclin D3 associates with RUNX1 "
        "residues 213-289 and competes with CBFbeta, lowering RUNX1 affinity "
        "for target DNA. One cyclin per RUNX1, reversible, both returned on "
        "dissociation. Borrow the l07_esbaf45 1/(U T) capture and 2 T "
        "residence; no constant is reported."
    )


pair = cell.stock(nucleus, "cyclin_d3_cdk4_runx1", U)
# Free RUNX1 keeps its one policy inside the l05_runx1_notch4 component and
# nuclear D3-CDK4 its one in l10_ccnd3. The one stock declared here is spent
# only by this component's own dissociation, so it takes no policy, and it
# carries no loss of its own: the paired state is protected over the pulse.
parts: tuple[Component, ...] = (
    CyclinRunxContact(scaffold=cyclin, partner=runx1, assembled=pair).named("l07b_ccnd3_runx1_contact"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
