"""R-HSA-9931850. The second sugar aldose reductase takes, and the one
whose polyol has nowhere to go.

l02_akr1b1 reduces cytosolic glucose to sorbitol with NADPH, using a
measured glucose half-point of 0.68 mM (PMID 3933003, partially
purified human erythrocyte enzyme, activated form) at 1 mM per U.
This file gives the same enzyme its other substrate: the cytosolic
galactose of l05_gba3, the alpha-accessible pool that GALK1
phosphorylates in l03_galt and that GALM interconverts in l10_galm.

What limits the step: free galactose, now contested between
phosphorylation by GALK1, mutarotation and this reduction; cytosolic
NADPH, which sorbitol production, thioredoxin reductase and
sepiapterin reductase also spend; and the activated reductase cohort
itself, shared with the glucose branch, so a cell handling both
sugars divides one enzyme between them. The event's references are
PMID 7851421, 4270794, 14061735 and 12570032.

What the product does next, and this is the point: nothing. Galactose
reduced here leaves the Leloir route entirely. Galactitol is not
oxidized onward the way sorbitol is by sorbitol dehydrogenase, which
is the accepted reason it accumulates as an osmolyte in tissues
exposed to galactose, so no consumer is given and the pool only
grows. That is a real dead end rather than a missing step, and it is
what distinguishes this branch from the glucose one: every galactose
taken here is galactose that does not become galactose 1-phosphate,
UDP-galactose or glucose 1-phosphate, and every NADPH spent is NADPH
the reductive arms do not get.

Also fixed at its source: the one allocation on the alpha-accessible
galactose pool, declared in l10_galm, was at the default two unit
demands and the pool now has three, counting GALK1, the mutarotase
and this reduction, so its ceiling is raised there.

Absorbed or unresolved: no galactose-specific constant was obtained,
so the measured glucose half-point is borrowed unchanged and the two
sugars are treated as equally good substrates here. Aldose reductase
is generally described as reducing galactose at least as readily as
glucose, so that borrow is a conservative placeholder rather than a
result, and a measured galactose Km would replace it and change the
split between the branches. The anomeric preference of the reductase
is not resolved, so the alpha pool is taken as the accessible one, as
l10_galm takes it for GALK1. Protons are buffered and no galactitol
clearance or export is modeled. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_akr1b1 import AldoseReduction, enzyme
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GalactoseReduction(AldoseReduction):
    source = (
        "Reactome R-HSA-9931850 with P15121. The inherited law keeps "
        "the l02_akr1b1 NADPH-dependent form, its 1/(U T) efficiency "
        "at unit enzyme and donor and its measured 0.68 U glucose "
        "half-point, borrowed for galactose because no galactose "
        "constant was obtained. One NADPH and one sugar per polyol, "
        "the enzyme retained, protons buffered."
    )


galactitol = cell.stock(cytosol, "galactitol", U)
parts: tuple[Component, ...] = (
    GalactoseReduction(enzyme=enzyme, substrate=galactose, product=galactitol, donor=nadph,
                       spent=nadp).named("l05_akr1b1_galactose_reduction"),
    # No new policy: galactose keeps the one allocation of l10_galm,
    # whose ceiling this change raises, NADPH the share of l05_spr, and
    # the enzyme its supply and loss in l02_akr1b1, where it is read.
    # Galactitol is only formed here.
)
start: dict[Stock, Quantity] = {galactitol: 0 * U}
