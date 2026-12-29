"""R-HSA-9736970. TAZ-retained SMAD2:SMAD4 on the SMAD7 promoter.

Varelas 2008 (PMID 18568018, human embryonic stem cells) reports
that TAZ binds heteromeric Smad2/3-4 complexes after TGF-beta, that
the complexes fail to accumulate in the nucleus without it, and that
TAZ is recruited to TGF-beta response elements. The abstract names
no gene. SMAD7 as the element is the Reactome reading. No rate or
occupancy is given.

TAZ retention of nuclear SMAD2:SMAD4 is already in l07_wwtr1, where
the retained complex loads a reporter slot. Add only the second
target. A retained complex binds the SMAD7 response element of
l07_ski_smad7, the same site that SMAD3:SMAD4 induces and SKI:SMAD4
blocks, and gives it the induced weight. Its message joins the one
existing SMAD7 message and translation there.

So TAZ now feeds the negative feedback: more SMAD7 inhibits TGFBR1
in l12_tgfb1i1 and, once nuclear, blocks the SERPINE1 footprint in
l07_smad7_pai. Each engaged site also withholds one retained complex
from the reporter slot and one element from SMAD3 induction and SKI.
The SMAD3 arm of TAZ and ARC105 retention are not assigned.

Conditional on a nuclear TAZ pulse and receptor-activated SMAD2,
both absent by default, and on the supplied promoter cohort of
l07_ski_smad7. Compare SMAD7 message and receptor inhibition at
matched SMAD2 and SKI with and without TAZ. Count each engaged site
as one element, one WWTR1, one SMAD2 with two phosphates and one
SMAD4. No new Pol II weight, protein supply or loss. Implemented
and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_ski_smad7 as gene, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_wwtr1 import retained
from runs.nuclear_inventory import cell, nucleus


class TazSmadSite(gene.InhibitorSite):
    source = (
        "PMID 18568018. One retained complex per element. Borrow the "
        "SERPINE1-scale 1/(U T) accessible binding and 2 T dwell used "
        "for the other regulators of this element."
    )


class TazSmadSevenOutput(MNTTemplate):
    source = (
        "Assume the weight of the SMAD3-induced state, the l04_mnt "
        "completion share, with rapid export."
    )


engaged = cell.stock(nucleus, "smad7_wwtr1_smad2_smad4", U)
# The retained complex and the element each have one policy with their
# owners. The engaged state is drawn only by its own release.
parts: tuple[Component, ...] = (
    TazSmadSite(free=retained, vacant=gene.vacant, bound=engaged, opened=ac.opened,
                closed=ac.closed).named("l07b_smad7_wwtr1_binding"),
    TazSmadSevenOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=engaged, message=gene.message).named("l07b_smad7_wwtr1_output"),
)
start: dict[Stock, Quantity] = {engaged: 0 * U}
