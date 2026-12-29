"""Put PSIP1 on the menin-bearing MLL2 complex and tether it to H3K36me3,
the same way the MLL1 arm already does.

Reactome R-HSA-9821902 "PSIP1 binds MEN1 associated with MLL2 complex"
(human release 99, in R-HSA-9772755 Formation of WDR5-containing
histone-modifying complexes), the sibling of R-HSA-9818954 for MLL1.

Measured context. PMID 23508102 (van Nuland et al., Mol Cell Biol 2013),
the event's one reference, is the quantitative dissection of the human
SET1/MLL complexes that places Psip1, an H3K36me reader, with these
complexes. The MLL1 arm in l04_kmt2a_psip1 carries the rest of the
evidence this inherits: PMID 18598942 for menin linking MLL proteins with
LEDGF on target genes, and PMID 22327296 for the menin pocket presenting
the LEDGF surface, which is why PSIP1 needs the menin-bearing form and not
the bare complex. No affinity or rate is reported for either complex, so
every scale here is borrowed from that arm unchanged.

What this needs and adds. l04b_men1_kmt2b docked menin on the assembled
KMT2B complex; this file is the step after it, so it exists only because
that state does. One PSIP1 docks on one menin-bearing KMT2B complex and
the ternary then holds one H3K36me3 tail equivalent, returning it intact.
Both the docked and the tethered forms keep KMT2B's terminal me2 to me3
transfer at the plain rate, as the MLL1 arm keeps its two transfers, so
the partition moves which complex holds what rather than how fast the mark
is written.

Which free partner becomes limiting, and who sees it. Free PSIP1, the pool
l04_kmt2a_psip1 declares, supplies and allocates: it was reserved for the
MLL1 complex and is now drawn by both, so a PSIP1 on MLL2 is one not
tethering MLL1 to chromatin. Menin is limiting one step earlier, shared
between MLL1, MLL2 and SMAD3 as recorded in l04b_men1_kmt2b. The H3K36me3
pool is read and returned, not consumed, but the tethered complexes hold
tails while bound, so the KDM4A and KDM4B erasers and the other K36me3
readers see fewer free marks. The menin-bearing KMT2B complex gains its
one allocation policy with its declaration in l04b_men1_kmt2b for the draw
this adds.

What is left out. Target selection is the point of a chromatin tether and
this cell has no MLL target loci: the K4 and K36 states are shared pools,
so a tethered complex writes into the same pool as a free one. The
recruitment that PMID 18598942 measured is therefore represented as
occupancy and competition only, which is recorded here rather than
claimed as locus specificity.

Supply menin and PSIP1 and compare the docked and tethered MLL1 and MLL2
complexes, free K36me3 and K4me3. Illustrative, not a prediction.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l04_kmt2a_men1_hcfc1 import DockedK4Transfer
from runs.contributions.l04_kmt2a_psip1 import K36Tether, PsipDocking, psip1
from runs.contributions.l04b_men1_kmt2b import docked as with_menin
from runs.contributions.l07_kdm4a import me3 as k36me3
from runs.contributions.l07_kmt2a import me2, sah, sam
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class Mll2PsipDocking(PsipDocking):
    source = (
        "R-HSA-9821902, PMID 23508102. One PSIP1 on one menin-bearing "
        "KMT2B complex, needing both partners as in the MLL1 arm, with "
        "the same borrowed 1/(U T) contact and 2 T residence."
    )


class Mll2K36Tether(K36Tether):
    source = "PMID 23508102 for H3K36me reading. One tail equivalent per ternary, mark returned."


class Mll2PsipTransfer(DockedK4Transfer):
    source = "Keep the l07_kmt2b terminal transfer unchanged under PSIP1, as the MLL1 arm does."


docked, tethered = (cell.stock(nucleus, key, U) for key in (
    "kmt2b_complex_men1_psip1", "h3k36_me3_psip1_men1_kmt2b_complex",
))
# Free PSIP1 keeps its one policy in l04_kmt2a_psip1, K36me3 its own in
# l07_kdm4b and the menin-bearing KMT2B complex its own in
# l04b_men1_kmt2b. PSIP1 release and the tether both draw the ternary, so
# its policy sits here; only release draws the tethered form.
parts: tuple[Component, ...] = (
    Mll2PsipDocking(scaffold=with_menin, partner=psip1,
                    assembled=docked).named("l04b_kmt2b_men1_psip1_docking"),
    RemodelerAccess(pool=docked).named("l04b_kmt2b_men1_psip1_access"),
    Mll2K36Tether(scaffold=k36me3, partner=docked,
                  assembled=tethered).named("l04b_kmt2b_psip1_k36me3_tether"),
    *(Mll2PsipTransfer(enzyme=enzyme, substrate=me2, product=me3, donor=sam, spent=sah,
                       opened=ac.opened, closed=ac.closed).named(f"l04b_{tag}_write_me3")
      for tag, enzyme in (("kmt2b_men1_psip1", docked), ("kmt2b_psip1_k36me3", tethered))),
)
start: dict[Stock, Quantity] = {docked: 0 * U, tethered: 0 * U}
