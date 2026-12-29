"""GP-O43169-0006809. Outer membrane cytochrome b5 reduces nitrite to NO.

PMID 24500710 is the primary evidence behind the CYB5B annotations for
nitrite reductase (NO-forming) activity and nitric oxide biosynthesis.
The reaction it reports is ferrous cytochrome b5 reducing nitrite to
nitric oxide, leaving the ferric heme, which CYB5R3 then reduces again
with NADH. The abstract was not re-read for this change, so no rate is
taken from it.

l03_mtarc2 already keeps ferric and ferrous CYB5B on the outer membrane
with CYB5R3 recharging them from NADH, and spends the ferrous form on
mARC2 hydroxyarginine reduction; l05_mtarc1 spends the same pool on
mARC1. Cytosolic nitrite sits in l03_ngb, where only deoxy neuroglobin
reduces it, and the nitric oxide made there is taken up by cytoglobin
in l02_cygb. Nothing linked CYB5B to either.

Another component sees a second nitrite reductase that is not a globin.
Nitrite now competes for reduced b5 with mARC1 and mARC2, so a nitrite
load slows hydroxyarginine return to arginine, while NADH supply through
CYB5R3 sets how fast NO can be made. The NO joins the pool cytoglobin
oxidizes to nitrate, which spends its own b5 and NADPH, so one nitrogen
can pass from nitrite to nitrate across two b5-dependent steps.

Limits. The hypoxic switch that favours nitrite reduction over oxygen
chemistry is not resolved: this runs at any oxygen. Cytosolic nitrite
starts empty in l03_ngb, so the resting cell makes none of this NO.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_cygb import nitric_oxide
from runs.contributions.l03_mtarc2 import ferric, ferrous
from runs.contributions.l03_ngb import nitrite


class NitriteReduction(Component):
    source = (
        "PMID 24500710 for the reaction and its direction. Assumed rate: "
        "1/(U T), the scale l03_ngb borrows for ferrous neuroglobin with "
        "nitrite, so the two reductases compare directly at equal ferrous "
        "heme. One electron per nitrite, water and protons buffered, as "
        "in l03_mtarc2."
    )
    ferrous: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    nitrite: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * ferrous * nitrite,
        per_cycle=[move(1, ferrous, ferric), move(1, nitrite, product)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    NitriteReduction(ferrous=ferrous, ferric=ferric, nitrite=nitrite,
                     product=nitric_oxide).named("l03_cyb5b_nitrite_reduction"),
)
# Reduced b5 keeps its policy in l05_mtarc1 and cytosolic nitrite its own
# in l03_ngb. Illustrative: pulse nitrite and compare NO and arginine
# return across NADH supply to CYB5R3.
start: dict[Stock, Quantity] = {}
