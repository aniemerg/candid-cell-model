"""Dock the same AKAP95-family adaptor on the MLL2 complex, so one AKAP8L
has to choose between the two methyltransferases this cell assembles.

Reactome R-HSA-9821366 "AKAP8L binds MLL2 complex" (human release 99, in
R-HSA-9772755 Formation of WDR5-containing histone-modifying complexes),
the sibling of R-HSA-9821368 for the MLL1 complex, with the same WRAD
members, ASH2L, DPY30 and RBBP5, in the annotated complex.

Measured context, and the same transfer of identity. PMID 23995757
(Jiang et al., Nat Struct Mol Biol 2013) is the one reference for both
events: AKAP95 associates with MLL complexes and directly enhances their
H3K4 methyltransferase activity, with depletion weakening retinoic acid
gene induction in mouse ES cells. The abstract tests AKAP95 (AKAP8) and
Reactome assigns the paralog AKAP8L; l04_akap8l_kmt2a already records
that family transfer and this file inherits it rather than restating it
as if it were measured. The paper does not separate MLL1 from MLL2, so
treating both complexes as adaptor targets follows Reactome, and no
affinity, fold or stoichiometry is taken from it.

What this adds, and why it is not the MLL1 arm again. l04_akap8l_kmt2a
docks AKAP8L on assembled KMT2A and doubles the me0 to me1 and me1 to me2
transfers. The KMT2B complex of l07_kmt2b is a different enzyme on a
different step: it takes the WRAD module from KMT2A and performs the
terminal me2 to me3 transfer. Docking here therefore accelerates the mark
that l07_taf3_reader and the other K4me3 readers act on, not the earlier
two, and the two arms now compete for one adaptor. That competition is
the answer to which free partner becomes limiting: free AKAP8L is absent
unless supplied and is drawn by both dockings and by its own loss, so
every molecule on the MLL2 complex is one not accelerating MLL1, and the
balance between me2 accumulation and me3 completion shifts with it.

What else sees it. A docked KMT2B complex is still the same assembled
enzyme stock, which l04_myc_kmt2b draws for the MYC-WNT loop and
l07_kmt2b draws to return WRAD to KMT2A, so adaptor occupancy competes
with those too; the assembled complex keeps its one allocation policy in
l07_kmt2b and free AKAP8L keeps its own in l04_akap8l_kmt2a, and only
release draws the docked state declared here. The faster me3 completion
draws more SAM and leaves more SAH, the pools l07_kmt2a owns.

Assumed. One adaptor per assembled complex with 1/(U T) contact and 2 T
residence, inherited from the MLL1 arm, and twice the plain 0.3/(U² T)
terminal transfer scale with the same open-fraction access, which is the
same doubling the MLL1 arm assumes from the paper's qualitative
enhancement. The docked complex is the retained catalyst and is not
consumed. Whether one AKAP8L can hold two complexes, and whether the
adaptor changes WRAD exchange itself, are unresolved and left out.

Supply AKAP8L and compare K4me2, K4me3, the MYC-WNT loop occupancy and
SAM use with the adaptor present and absent. Illustrative, not a
prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l04_akap8l_kmt2a import AdaptorDocking, DockedTransfer, akap8l
from runs.contributions.l07_kmt2a import me2, sah, sam
from runs.contributions.l07_kmt2b import active
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class Mll2Docking(AdaptorDocking):
    source = (
        "R-HSA-9821366, PMID 23995757. Same one adaptor per assembled "
        "complex, 1/(U T) contact and 2 T residence as the MLL1 arm. No "
        "measured difference between the two complexes is available."
    )


class Mll2DockedTransfer(DockedTransfer):
    source = (
        "PMID 23995757, direction only. Twice the l07_kmt2b terminal "
        "0.3/(U² T) encounter with the same open-fraction access, the "
        "same doubling the MLL1 arm assumes. One SAM to SAH per mark."
    )


docked = cell.stock(nucleus, "kmt2b_complex_akap8l", U)
# Free AKAP8L keeps its one policy in l04_akap8l_kmt2a, the assembled
# KMT2B complex its own in l07_kmt2b, and the K4 states and SAM theirs in
# l07_kmt2a, l07_phf8 and l07_lsd1. Only release draws the docked state.
parts: tuple[Component, ...] = (
    Mll2Docking(scaffold=active, partner=akap8l, assembled=docked).named("l04b_akap8l_kmt2b_docking"),
    Mll2DockedTransfer(enzyme=docked, substrate=me2, product=me3, donor=sam, spent=sah,
                       opened=ac.opened, closed=ac.closed,
                       activity=0.6 / (U * U * T)).named("l04b_akap8l_kmt2b_write_me3"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
