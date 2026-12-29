"""Which step makes CDK4 negative for MyoD: a complex in which neither works.

P11802 (CDK4) against P15172 (MYOD1). PMID 10022835 (Zhang, Wei, Zhao
and Paterson 1999, EMBO J) reports that CDK4 directly inhibits MyoD
function by binding it, coupling the cell cycle to muscle
differentiation, and that the inhibition does not need the kinase to
be active. PMID 10601020 (Zhang, Zhao, Wei and Paterson 1999, EMBO J)
reports the other direction from the same contact: MyoD directly
inhibits G1 cdk kinase activity, which is how a myoblast withdraws
from the cycle and differentiates. The third record listed was not
consulted and nothing here rests on it.

So the physiological step is one complex in which both partners are
out of action, and that is how it is built. A competent MyoD dimer
caught by CDK4 cannot occupy a promoter, and the CDK4 in that complex
is out of the pool that pairs with cyclin D1, so it cannot be
activated either. One reversible contact carries both reported
directions without inventing a second mechanism for each, and because
the record says the inhibition is kinase-independent, no ATP is spent
and no phosphate changes hands.

Reconciling the two locations. The relationship lists CDK4 as
cytoplasmic and MyoD as nuclear, and the records put the contact on
MyoD, which is nuclear. The CDK4 cohort used is the HSP90-released,
productive one of l02_cdc37, which is also what l02_cdk4_release draws
into its nuclear cyclin D1 pair and what l07_znf217_p15 lets p15 hold,
so taking from that pool for a nuclear contact follows how the cell
already treats it rather than adding a transit the records do not
describe.

What another component sees. Every dimer held is one fewer competent
MyoD for the miR-206 promoter of l05_mir206, the MYOG promoter of
l07_myog, the SIX4-primed site of l01_six4 and the dimer exchange of
l12_myod1, so less miR-206, less myogenin, and through myogenin less
of the CHRND delta-subunit supply that l01_myog_chrnd builds. Running
the other way, every CDK4 held is one fewer for the cyclin D1 pairing
of l02_cdk4_release and l10_ccnd2 and so less reaching the CDK7
activation step, the UBTF reaction and RB1; it also competes with the
p15 capture of l07_znf217_p15 for the same free kinase. That pair of
consequences is the coupling the two records describe, expressed in
the cell's own pools, and it makes this contact a switch between
cycling and differentiation rather than a one-way inhibition.

What is not claimed. No phosphorylation of MyoD by CDK4 is added: the
records attribute the inhibition to binding and say it does not need
kinase activity, and inventing a substrate would go past them. Nothing
is said here about cyclin D1 competing with MyoD for the same surface
on CDK4, because neither record resolves that; the two simply draw on
one free pool, which is competition without a shared-interface claim.
No myotube development step beyond the existing myogenic promoters is
added, since that is as far as the cell goes.

Units and provenance. Measured: the direct CDK4 inhibition of MyoD
function and its independence from kinase activity (PMID 10022835);
the reciprocal inhibition of G1 cdk activity by MyoD and its link to
cycle withdrawal (PMID 10601020). Borrowed: 1/(U T) association and
0.5/T release, a 2 T dwell, the scale the cell uses for its other
nuclear factor contacts, including the InkCapture of l07_znf217_p15 on
this same kinase pool; two uses per T for a shared pool from
l09_turnover. Assumed: one CDK4 per MyoD dimer, which no record
measured, and that the whole dimer is withheld rather than only its
DNA-binding surface. No affinity, copy number or rate is taken from
any source, and neither partner gains a supply or loss here.

Illustrative comparison, not a prediction. At the MyoD and promoter
supply l05_mir206 and l07_myog use, give released CDK4 at 0, 0.5 and
1 U and compare held complexes, free MyoD, miR-206 and MYOG occupancy,
and the cyclin D1:CDK4 pairs that lose the same kinase; then add p15
from l07_znf217_p15 so the two ways of withholding CDK4 compete.
Implemented and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_cdc37 import released
from runs.contributions.l05_mir206 import myod
from runs.nuclear_inventory import cell, nucleus


class MyodSequestration(Component):
    source = (
        "PMID 10022835 gives a direct, kinase-independent inhibition of "
        "MyoD by CDK4 and PMID 10601020 the reciprocal inhibition of "
        "G1 cdk activity by MyoD, neither with a rate, affinity or "
        "stoichiometry. Model both as one complex that withholds each "
        "partner from its own route: no ATP is spent, nothing is "
        "phosphorylated, and no activity is assigned to the complex. "
        "Assume one kinase per dimer and borrow the 1/(U T) "
        "association and 2 T dwell the cell uses for its other nuclear "
        "contacts on this kinase pool. Both partners return whole on "
        "release, so this is a redistribution and not a loss."
    )
    kinase: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * kinase * dimer,
                 per_cycle=[spend(1, kinase), spend(1, dimer), form(1, held)],
                 publish_extent=True)
    leave = cycle(rate=off * held,
                  per_cycle=[spend(1, held), form(1, kinase), form(1, dimer)])


held = cell.stock(nucleus, "cdk4_competent_myod_dimer", U)
parts: tuple[Component, ...] = (
    # Released CDK4 keeps the policy l07_znf217_p15 holds over it and the
    # competent MyoD dimer the one l07_myog holds; neither gets a second
    # policy, supply or loss here. The complex declared here is claimed only
    # by its own release, so it needs none.
    MyodSequestration(kinase=released, dimer=myod, held=held).named("l12b_cdk4_myod1_sequestration"),
)
# Count one CDK4 across the released pool, this complex, the p15 complex,
# the cyclin D1 pair and the activated kinase, and one MyoD dimer across its
# competent pool, this complex and each promoter it occupies.
start: dict[Stock, Quantity] = {held: 0 * U}
