"""Dock menin on the MLL2 complex as well, so one menin pocket has to serve
both trithorax methyltransferases this cell assembles.

Reactome R-HSA-9818682 "MEN1 binds MLL2 complex" (human release 99, in
R-HSA-9772755 Formation of WDR5-containing histone-modifying complexes),
the sibling of the MLL1 contact that l04_kmt2a_men1_hcfc1 implements,
with the WRAD subunits in the annotated complex.

Measured context. PMID 14992727 (Hughes et al., Mol Cell 2004) found
menin associating with a trithorax family histone methyltransferase
complex and with the hoxc8 locus, which is the contact. PMID 22327296
(Huang et al., Nature 2012) is the one that makes the pool matter: the
same pocket in menin binds both MLL and JUND, with opposite effects on
transcription, so a menin molecule is committed to one partner at a time
and cannot serve two. PMID 23508102 (van Nuland et al., Mol Cell Biol
2013) is the stoichiometry survey for these complexes and PMID 23995757
(Jiang et al., Nat Struct Mol Biol 2013) the adaptor study behind the
neighbouring events. None gives an affinity for MLL2 specifically, so the
contact scales are borrowed from the MLL1 arm unchanged.

What this adds. l04_kmt2a_men1_hcfc1 docks menin on assembled KMT2A and
then HCF-1 on top of it, and writes K4 from the docked forms.
l07_kmt2b assembles the KMT2B complex by taking the WRAD module from
KMT2A and performs the terminal me2 to me3 transfer. Menin had no MLL2
form, so the whole menin pool was effectively reserved for MLL1 and the
SMAD3 contact. This arm gives KMT2B the same docking, with the docked
complex carrying on the terminal transfer at the unchanged rate, which is
the assumption the MLL1 arm states for menin and HCF-1 and this one
inherits.

Which free partner becomes limiting, and who sees it. Available menin,
declared and allocated in l07_men1_smad3, where it also binds SMAD3. With
this arm it is drawn by three contacts and its own handling, so menin on
the MLL2 complex is menin unavailable to MLL1 and to SMAD3: the KMT2A
docked writer, the HCF-1 form stacked on it and the menin-SMAD3 contact
all fall as this one rises. PMID 22327296 is what licenses reading that
as a real exclusion rather than bookkeeping, since the MLL pocket is a
single site. JUND, the competitor in that paper, has no stock here, so
that arm of the competition is unknown, not zero, and is the obvious
thing to add next: it would draw on the same pool with the opposite
transcriptional sign.

What the changed form does not do. The docked complex writes me3 at the
same rate as the undocked one, so the partition does not change total K4
methylation by itself; what it changes is menin availability and which
complex holds it. Menin's own role in target selection, the hoxc8 locus
of PMID 14992727 included, is not represented because this cell has no
MLL target loci as such: the K4 states are a shared pool. That is a
limitation of the substrate representation, not of this contact.

Supply menin and compare the docked MLL1 and MLL2 complexes, the
menin-SMAD3 contact, K4me2 and K4me3. Illustrative, not a prediction.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l04_kmt2a_men1_hcfc1 import DockedK4Transfer, MeninDocking
from runs.contributions.l07_kmt2a import me2, sah, sam
from runs.contributions.l07_kmt2b import active
from runs.contributions.l07_men1_smad3 import menin
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class Mll2MeninDocking(MeninDocking):
    source = (
        "R-HSA-9818682, PMID 14992727. One menin per assembled KMT2B "
        "complex, with the same 1/(U T) contact and 2 T residence as the "
        "MLL1 arm. PMID 22327296 supports one partner per pocket."
    )


class Mll2MeninTransfer(DockedK4Transfer):
    source = (
        "Keep the l07_kmt2b terminal transfer unchanged under menin, as "
        "the MLL1 arm does: no rate effect is reported, only association. "
        "The docked complex is the retained catalyst."
    )


docked = cell.stock(nucleus, "kmt2b_complex_men1", U)
# Available menin keeps its one policy in l07_men1_smad3, the assembled
# KMT2B complex its own in l07_kmt2b, and the K4 states and SAM theirs in
# l07_kmt2a and l07_phf8. The docked state is drawn by its own release and
# by the PSIP1 docking of l04b_psip1_kmt2b, so its policy sits here.
parts: tuple[Component, ...] = (
    Mll2MeninDocking(scaffold=active, partner=menin, assembled=docked).named("l04b_kmt2b_men1_docking"),
    Mll2MeninTransfer(enzyme=docked, substrate=me2, product=me3, donor=sam, spent=sah,
                      opened=ac.opened, closed=ac.closed).named("l04b_kmt2b_men1_write_me3"),
    RemodelerAccess(pool=docked).named("l04b_kmt2b_men1_access"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
