"""R-HSA-9612483. EGR2 joins EGR1 on the shared NAB2 element.

Already present, and what is missing. l07_nab2 owns the responsive
NAB2 site cohort: mobile EGR1 occupies it, the occupied site
templates NAB2 message, translation makes free NAB2, and NAB2 masks
EGR1 both at this site and on the EP300 reporter of l04_nab1. The
Reactome event names EGR1, EGR2 and EGR3 together at this promoter,
and only the EGR1 arm existed. Nuclear EGR2 (declared in l04_hoxb3,
translated in l04_pou3f1, policy in l01_mpz) so far served only the
HOXB3 enhancer, the ID2 and ID4 promoters and MPZ. This change puts
it on the NAB2 element too.

Measured. Kumbrink 2010 (PMID 20506119, melanoma and carcinoma
cells) shows EGR1, EGR2 and EGR3 each induce NAB2; that EGR1 and
EGR3 act in concert and are more potent activators of NAB2
transcription than EGR2; that EGR1-, EGR2- and EGR3-induced NAB2
promoter activity runs through similar cis-regulatory elements; and
that activation by each EGR is repressed by NAB2. siRNA against EGR2
or EGR3 lowered endogenous NAB2, and depleting EGR3 lowered EGR2 as
well. Its kinetics put EGR1 behind low NAB2 expression and EGR2 with
EGR3 behind maximal, sustained expression. Svaren 1998 (PMID
9774344) shows NAB1 and NAB2 bind the conserved R1 domain of both
Egr1 and Egr2/Krox20 and repress Egr target promoters, with NAB2
repressing Egr2-driven FGF-2 activation. Swirnoff 1998 (PMID
9418898) adds that Nab corepressors repress three NGFI-A family
members including Krox20 and Egr3, and that Nab1 does not block DNA
binding or nuclear localisation, which is why masking here keeps the
factor on the site rather than removing it. Svaren 1996 (PMID
8668170) is the original NAB2 corepressor and induction report.

Not measured here: how much weaker EGR2 is than EGR1 at this
promoter, any rate or occupancy, and any affinity difference between
the two factors for the element.

The two sides of the same element. Because the measured cis elements
are shared, one site holds one factor, EGR1 or EGR2, not both. So
raising EGR2 takes sites away from EGR1 and vice versa, while both
add NAB2. An EGR2-occupied site templates at half the EGR1 weight,
and free NAB2 masks it through the same R1 contact, keeping EGR2 on
the DNA. Sum vacant, EGR1-occupied, EGR1-masked, EGR2-occupied and
EGR2-masked for the cohort.

What becomes limiting, and who sees it. Free EGR2: every occupied or
masked site here withholds one from the HOXB3 enhancer, the ID2 and
ID4 promoters and MPZ. Free NAB2: the new masked state competes with
the existing NAB2 feedback at EGR1-occupied sites and with the EP300
reporter mask, so adding EGR2 sites spreads the same corepressor
thinner. And more NAB2 overall means more masking of EGR1, which
lowers mobile EGR1 available to midnolin delivery, its own gene,
CDK5R1, TRIB1, the TF region, TPH1, the VGF GSG element and the RRAD
element. The vacant cohort now has two claimants, so its one
allocation policy was added to its owner l07_nab2 with this change.

Borrowed. The l04_id2_egr2 EgrTwoBinding capture, 1/(U T) on
accessible promoters with 2 T residence, matching the EGR1 binding
l07_nab2 already uses at this site so the two factors differ only in
output weight. The l04_nab1 EGRMask at 1/(U T) with 2 T residence,
as l07_nab2 uses for its own feedback. The l04_mnt completion share
and background denominator through l07_nab2's output form.

Assumed. One EGR2 per site and one NAB2 per masked site. The EGR2
weight is half the EGR1 weight: the direction is measured, the
number is not, and it is the first thing to replace. EGR3 has no
pool, message or turnover in this cell, so its arm of the event is
unknown here, not zero; Kumbrink's finding that EGR3 depletion also
lowers EGR2 is the reason an EGR3 pool would change this result
rather than just add to it. The opposite sign Kumbrink reports in T
lymphocytes, where EGR2 and EGR3 inhibit NAB2, is not represented:
this file takes the neuroectodermal and epithelial context the paper
measured, and the sign is context-dependent, not settled.

Conditional on that context: the site cohort and both factors start
where their own modules put them, which is zero, so nothing changes
until a cohort and a factor are supplied. Compare NAB2 message, free
NAB2, masked EGR1 sites, the EP300 reporter and free EGR2 at a fixed
site cohort with EGR1 alone, EGR2 alone, and both. Count one factor
and one site per occupied state and one extra NAB2 per masked state.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l07_nab2 as n2, transcription as tx
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_id2_egr2 import EgrTwoBinding
from runs.contributions.l04_nab1 import EGRMask
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Egr2Nab2Site(EgrTwoBinding):
    source = (
        "R-HSA-9612483, PMID 20506119: EGR1-, EGR2- and EGR3-induced NAB2 "
        "promoter activity runs through similar cis-regulatory elements, so "
        "one site takes one factor. Borrow the l04_id2_egr2 1/(U T) "
        "accessible encounter and 2 T residence, matching the EGR1 binding "
        "l07_nab2 already uses here."
    )


class Egr2Nab2Output(Component):
    source = (
        "PMID 20506119: EGR1 and EGR3 are more potent activators of NAB2 "
        "transcription than EGR2. Direction measured, ratio not reported, so "
        "assume half the EGR1 weight, replaceable. Otherwise the l04_mnt "
        "completion share and background denominator that l07_nab2 uses."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    relative = parameter(0.5, nonnegative=True)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=relative * ac.elongation.turnover * productive * available
        / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


class Egr2Nab2Mask(EGRMask):
    source = (
        "PMID 9774344 and PMID 9418898: NAB2 binds the conserved R1 domain of "
        "Egr2/Krox20 as well as Egr1 and represses Egr target promoters, and "
        "Nab proteins do not block DNA binding, so the masked factor stays on "
        "the site. PMID 20506119 confirms NAB2 represses the EGR2-driven "
        "promoter. Match the l04_nab1 1/(U T) and 2 T residence."
    )


occupied, masked = states = tuple(cell.stock(nucleus, key, U) for key in (
    "nab2_egr2", "nab2_egr2_feedback",
))
# Nuclear EGR2 keeps its one policy in l01_mpz, free NAB2 and the EGR1-occupied
# cohort theirs in l07_nab2, which also now carries the one policy for the
# vacant site cohort this change gave a second claimant. Of the two stocks
# declared here only the occupied state has two spenders.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=occupied).named("l07b_nab2_egr2_access"),
    Egr2Nab2Site(free=egr2, vacant=n2.site, bound=occupied, opened=ac.opened,
                 closed=ac.closed).named("l07b_nab2_egr2_binding"),
    Egr2Nab2Output(productive=ac.productive, actb=tx.actb_available,
                   aldh2=tx.aldh2_available, available=occupied,
                   message=n2.message).named("l07b_nab2_egr2_output"),
    Egr2Nab2Mask(repressor=n2.chain, exposed=occupied,
                 masked=masked).named("l07b_nab2_egr2_feedback"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
