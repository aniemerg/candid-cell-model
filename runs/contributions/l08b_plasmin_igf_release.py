"""R-HSA-381461. Plasmin is the third protease on the IGFBP3 complex.

Reactome gives the IGF:IGFBP3:ALS complex three proteases and the cell
now has the other two: cathepsin G in l08b_ctsg_igf_release and a
metalloproteinase in l08b_mmp_igf_release, both built on one cleavage
component so that they differ only in which enzyme they read. This is
the plasmin route, built the same way on the extracellular plasmin that
l06_prommp1 declares and that l06_plasmin_mmp13 already uses to mature
and then shorten MMP13.

What limits it, and the loop it closes. The complex, shared with the
other two cuts under the one policy in l01_igfals, and plasmin itself,
which is the same accessible extracellular pool that activates proMMP1
and proMMP13. That makes the two routes on this substrate less
independent than they look: plasmin both cuts the complex directly and
is what matures the metalloproteinase that cuts it in
l08b_mmp_igf_release, so supplying plasmin raises hormone release twice
over, once directly and once through MMP13. Removing plasmin leaves
cathepsin G as the only route. Nothing here consumes plasmin, as the
other cuts retain their enzymes.

How it affects the next use of the product. As for the other two: one
IGF1 returns to the released pool of l11_syt10, where IGFBP3, IGFBP4 and
IGFBP5 can load it again or a receptor can read it, and one cut
remainder joins the shared ledger that l08b_ctsg_igf_release declares,
keeping the cleaved IGFBP3 with the acid-labile subunit and returning
neither to its free pool.

Evidence by kind. Measured, or asserted by the record's references
(PMID 12379487, PMID 17047378, PMID 12466191, PMID 11739083): that
plasmin cleaves the IGF binding protein complex. Only that is taken from
them. Borrowed: the whole form, from the TernaryCleavage component of
l08b_ctsg_igf_release instantiated unchanged, so the rate, the 1 U
substrate midpoint and the single irreversible step are identical across
all three routes. Assumed: equal activity of the three proteases on this
complex, which nothing here distinguishes, so the comparison between
them is about which enzyme is present and what else it is doing rather
than about how fast each one is. Unknown, not zero: no kcat, Km or
cleavage site for plasmin on this substrate is converted.

Silent by default: the complex and the plasmin pool both start empty.
Compare released IGF1, the ternary complex, mature MMP13 and the
collagen cut at matched IGFBP3 as plasmin varies, including zero, which
should move hormone release through both of its routes at once.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_igfals import ternary
from runs.contributions.l06_prommp1 import plasmin
from runs.contributions.l08b_ctsg_igf_release import TernaryCleavage, remainder
from runs.contributions.l11_syt10 import released


class PlasminCleavage(TernaryCleavage):
    source = (
        "R-HSA-381461 with PMID 11739083 and the family references for "
        "plasmin cleaving the complex. Every constant is the "
        "l08b_ctsg_igf_release one, so the three proteases on this "
        "substrate differ only in which pool they read. Plasmin is read "
        "and retained, and it is the same pool that matures the "
        "metalloproteinase of the other route."
    )


# No new stock: the complex, the released hormone, the shared remainder
# and the plasmin pool are all declared elsewhere.
parts: tuple[Component, ...] = (
    PlasminCleavage(enzyme=plasmin, complex_=ternary, hormone=released,
                    remainder=remainder).named("l08b_plasmin_ternary_cleavage"),
)
start: dict[Stock, Quantity] = {}
