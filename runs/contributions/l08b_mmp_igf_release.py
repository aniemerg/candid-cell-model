"""R-HSA-381435. A metalloproteinase cuts the same ternary complex.

Reactome gives the IGF:IGFBP3:ALS complex two proteases, and the cell now
has one of them: l08b_ctsg_igf_release cuts it with the pericellular
cathepsin G of l09_ctsg, freeing one IGF1 to the released pool of
l11_syt10 and leaving the cut IGFBP3 and acid-labile subunit as one
remainder. This record is the matrix metalloproteinase route to the same
product, and it is added the same way so the two can be compared.

Which enzyme. The record names the family rather than a member. The
cell's extracellular metalloproteinase cohort is the active MMP13 of
l02_mmp13, which already cuts type II and type III collagen there, so
that stock is read rather than a second protease declared. That is an
explicit substitution: MMP13 stands for the group, and the cleavage of
the binding-protein complex is not evidence that this particular member
does it. Several MMPs are reported to degrade IGFBP3, and which ones act
on the assembled ternary complex, in what order and at what rate, is not
settled by the references cited (PMID 12379487, PMID 17047378,
PMID 12466191, PMID 8817670); only that a metalloproteinase does.

What limits it, and what the two proteases do to each other. The complex
is the substrate and it is now drawn three ways: by this cut, by the
cathepsin G cut, and by whatever the ALS pairing in l01_igfals undoes,
all under the one policy added there. So the two proteases compete for
the complex, and each also has somewhere else to be: cathepsin G cuts
plasma fibronectin in l09_ctsg and MMP13 cuts collagen in l02_mmp13,
both from pools those files own. Raising either protease therefore moves
hormone release and matrix turnover together, and removing one leaves
the other able to free the hormone, which is the point of the record
having two.

How it affects the next use of the product. Exactly as the cathepsin G
route does: one IGF1 returns to the released pool, where IGFBP3 can load
it again in l01_igfals or a receptor can read it, and one cut remainder
joins the same ledger that route declares, holding the cleaved IGFBP3
and the acid-labile subunit together without returning the subunit to
the free pool that IGFBP5 competes for. Both products are shared, so the
totals stay comparable whichever protease made them.

Evidence by kind, rates. Borrowed: the TernaryCleavage component of
l08b_ctsg_igf_release instantiated unchanged, so this cut keeps its one
turnover per T per unit enzyme, its 1 U substrate midpoint and its single
irreversible step with no enzyme-substrate intermediate, which for MMP13
is a further simplification since its collagen route in l02_mmp13 does
hold one. No kcat, Km or cleavage site for either protease on this
substrate is converted, and nothing distinguishes their rates here, so
the comparison between them is about where each enzyme is needed rather
than about how fast each one is. Assumed: equal activity of the two on
the complex, and one IGF1 and one remainder per cut.

Silent by default: the complex and both proteases start empty. Compare
released IGF1, the ternary complex, collagen fragment sets and the
fibronectin cut at matched IGFBP3 as the two proteases are supplied in
turn and together. Count IGF1 across free, binary, ternary and
remainder. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_igfals import ternary
from runs.contributions.l02_mmp13 import active as protease
from runs.contributions.l08b_ctsg_igf_release import TernaryCleavage, remainder
from runs.contributions.l11_syt10 import released


class MetalloproteinaseCleavage(TernaryCleavage):
    source = (
        "R-HSA-381435 with PMID 12379487, PMID 17047378, PMID 12466191 "
        "and PMID 8817670 for a metalloproteinase cutting the complex. "
        "Every constant is the l08b_ctsg_igf_release one, so the two "
        "proteases differ only in which enzyme pool they read and in "
        "what else that enzyme is doing. MMP13 stands for the family; "
        "no member-specific evidence for this substrate is used, and "
        "the single irreversible step omits the enzyme-substrate "
        "intermediate that its collagen route in l02_mmp13 keeps."
    )


# No new stock: the complex, the released hormone, the cut remainder and
# the protease are all declared elsewhere.
parts: tuple[Component, ...] = (
    MetalloproteinaseCleavage(enzyme=protease, complex_=ternary, hormone=released,
                              remainder=remainder).named("l08b_mmp_ternary_cleavage"),
)
start: dict[Stock, Quantity] = {}
