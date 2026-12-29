"""R-HSA-1855213. INPP5B takes the 5-phosphate off soluble
Ins(1,3,4,5)P4, which is the pool two RasGAPs are waiting to bind.

The enzyme and the substrate are both here and were unconnected.
l11_inpp5b owns the one INPP5B cohort in this cell and uses it on the
lipid substrate, PI(4,5)P2 at the Golgi, with l01_inpp5b_rab8 recruiting
that same cohort through RAB8A. l12_itpkb owns the soluble
Ins(1,3,4,5)P4 that ITPKB makes from Ins(1,4,5)P3, and l10_itpk1_branch
holds the one allocation policy for it. Nothing removed that
tetrakisphosphate.

Which enzyme and which form. The type II 5-phosphatase INPP5B works on
both the lipid and the soluble substrate through the same catalytic
centre, so the cohort is read here rather than a second one being
declared. Its stock is named for Golgi recruitment while this reaction
is at the plasma membrane; this cell indexes both faces in cytosol and
does not resolve the enzyme's location, so what the single cohort
absorbs is exactly that distinction, and the two substrates add rather
than compete for it, since neither reaction occupies the enzyme.

What the changed form no longer does. Ins(1,3,4,5)P4 is what the RasGAP
pleckstrin homology domains bind: RASA3 at the membrane in l08_rasa3 and
RASA2 in its own module both take it from this pool, and that binding is
how it suppresses Ras and Rap signaling. Ins(1,3,4)P3 does not do that.
So every hydrolysis here is a unit those two reactions do not get, and
the limiting partner is the free tetrakisphosphate itself, under the
policy l10_itpk1_branch holds for it. One phosphate per hydrolysis joins
the cytosolic pool l10_nak owns.

The other enzyme on this step, and where the product goes. INPP5A
already makes the same cut in l10_itpk1_branch, which owns the
Ins(1,3,4)P3 pool and its policy; Reactome keeps the two phosphatases as
separate reactions and this is the INPP5B one, so both now draw on the
tetrakisphosphate and both feed one product pool. That pool is not a
dead end: ITPK1 there either restores position 5, returning the
tetrakisphosphate at one ATP, or phosphorylates position 6 instead,
sending the ring on to IPMK and IPPK toward InsP6. So which phosphatase
cuts does not change the product's fate, but how much is cut decides how
much of the RasGAP ligand survives and how much ring traffic reaches the
higher inositol phosphates.

Assumed. The kinetics. PMID 15474001, 1718960 and 7721860 establish the
reaction and the enzyme family's activity on both substrate classes
rather than constants in these units, so the house 1/(U T) at unit
enzyme and unit substrate is used, as for the other soluble inositol
phosphate steps here, with no preference asserted between the lipid and
the soluble substrate. Magnesium, water and protons buffered.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_itpk1_branch import three as product
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_inpp5b import active as inpp5b
from runs.contributions.l12_itpkb import ip4


class SolubleFivePhosphatase(Component):
    source = (
        "R-HSA-1855213 with PMID 15474001, 1718960 and 7721860: INPP5B "
        "removes the 5-phosphate of Ins(1,3,4,5)P4 to give Ins(1,3,4)P3. "
        "Assumed: the house 1/(U T) at unit enzyme and substrate, since "
        "no turnover number in these units was carried here, and that the "
        "single INPP5B cohort of l11_inpp5b serves this substrate as well "
        "as the Golgi lipid, which is what that stock absorbs. The enzyme "
        "is read and retained, so no enzyme-substrate complex is counted "
        "and the two activities add rather than dividing one pool. One "
        "phosphate released per hydrolysis, with magnesium, water and "
        "protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate,
        per_cycle=[move(1, substrate, product), form(1, phosphate)],
        publish_extent=True,
    )


# Nothing is declared here. The enzyme keeps its owner (l11_inpp5b, with
# its supply and loss and the RAB8A recruitment in l01_inpp5b_rab8), the
# tetrakisphosphate l12_itpkb, the Ins(1,3,4)P3 product and both of their
# allocation policies l10_itpk1_branch, and the phosphate l10_nak. This
# module only adds to the product pool, so no policy of its own is
# needed.
parts: tuple[Component, ...] = (
    SolubleFivePhosphatase(enzyme=inpp5b, substrate=ip4, product=product,
                           phosphate=phosphate_c).named("l05b_inpp5b_ip4_hydrolysis"),
)
# Compare INPP5B present or absent after an ITPKB pulse, at matched
# INPP5A: with it, the tetrakisphosphate falls faster, the RASA3 and
# RASA2 occupancies fall with it, and more ring traffic reaches the
# ITPK1 branch. Illustrative, since the rate is the house scale.
start: dict[Stock, Quantity] = {}
