"""R-HSA-1638053. HEXA takes the keratan GlcNAc terminus too, not only HEXB.

The keratan chain is already processed step by step in this cell: GALNS
removes the terminal galactose 6-sulfate (l02_galns_keratan), GLB1 cuts
the galactose and GNS removes the remaining sulfate (l02_glb1_keratan),
and the neutral beta-GlcNAc terminus that leaves is the one l09_hexb
trims with the HEXB dimer. That module's own note says it is written for
Hex B. Reactome assigns this cut to HEXA, the alpha-beta heterodimer,
which this cell already has for the GM2 route in l02_gm2a. Both isozymes
carry beta-hexosaminidase activity on a neutral terminus, so the honest
reading is not to replace HEXB but to let the two compete.

How the step changes the substrate reaching the next stage: the neutral
chain pool is now drawn by two enzymes instead of one, so a given keratan
load is cleared faster and the released GlcNAc, which NAGK phosphorylates
to GlcNAc 6-phosphate at one ATP in l09_hexb, arrives sooner. In the
other direction the competition runs back to the GM2 route: HEXA spent on
keratan termini is HEXA not spent on the GM2A-presented ganglioside in
l02_gm2a, so a keratan load slows ganglioside turnover. That is the same
question l02_glb1_keratan asks in its own title, now with the isozyme
Reactome names.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_gm2a import hexa
from runs.contributions.l09_hexb import Trimming, glycan, lumen, remainder, sugar


class KeratanTrimming(Trimming):
    source = (
        "Measured: Reactome R-HSA-1638053, 'HEXA cleaves the terminal GlcNAc "
        "from keratan sulfate', with HEXA (P06865) as the catalyst group; "
        "the alpha subunit is the one named, so the cell's existing "
        "alpha-beta heterodimer pool is used rather than a new cohort. "
        "O'Dowd et al. 1988 Biochemistry 27:5216 (PMID 2971395), the "
        "event's reference, is the oligosaccharide structure and amino acid "
        "sequence of the major glycopeptides of mature human "
        "beta-hexosaminidase: it establishes the mature enzyme, not a rate, "
        "and no constant is taken from it. "
        "Borrowed: the whole equation and both scales from the HEXB trimming "
        "in l09_hexb, which this subclasses, together with its neutral "
        "chain, trimmed chain and released sugar pools, so the two isozymes "
        "differ here only in which enzyme pool drives them; and the HEXA "
        "heterodimer with its supply and loss from l02_gm2a. "
        "Assumed: that HEXA and HEXB cut a neutral terminus at the same "
        "rate. The two isozymes differ in substrate preference, the alpha "
        "subunit being the one that handles negatively charged substrates, "
        "and no measured ratio for a neutral GlcNAc terminus is transferred "
        "here, so equality is a placeholder and the first value to replace; "
        "it is also the neutral choice, since asserting either isozyme is "
        "faster would be an invention. Water and lumen acidity are buffered "
        "as in l09_hexb, and the enzyme is retained."
    )


# No new stock and no new turnover: the HEXA heterodimer has one owner in
# l02_gm2a and every pool here belongs to l09_hexb. The neutral chain is now
# drawn by two enzymes, so it gains the allocation policy it lacked, in its
# owner l09_hexb; the trimmed chain and the released sugar are only formed
# here, and one chain and one sugar are counted once per cut, as there.
parts: tuple[Component, ...] = (
    KeratanTrimming(dimer=hexa, glycan=glycan, remainder=remainder, lumen=lumen,
                    sugar=sugar).named("l10_hexa_keratan_trimming"),
)
start: dict[Stock, Quantity] = {}
