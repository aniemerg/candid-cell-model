"""Dock HCF-1 on the SET1A complex, so the scarce scaffold this cell shares
between mitochondrial promoters, KMT2A and THAP3 has a fourth claimant.

Reactome R-HSA-9821486 "HCFC1 binds SET1A complex" (human release 99, in
R-HSA-9772755 Formation of WDR5-containing histone-modifying complexes),
with the WRAD subunits and WDR82 in the annotated complex.

Measured context. PMID 12670868 (Wysocka et al., Genes Dev 2003) is the
contact and it names what the contact is for: HCF-1 tethers the human
Sin3 deacetylase and the trithorax-related Set1/Ash2 H3-K4
methyltransferase together, selectively, so the HCF-1-bound form of this
complex is the one that sits next to a deacetylase. PMID 17998332 (Lee
and Skalnik, Mol Cell Biol 2008) and PMID 18838538 (Wu et al., Mol Cell
Biol 2008) concern WDR82, which is already a subunit of the complete
complex in l04_set1a, and are context here rather than parameters. PMID
23508102 (van Nuland et al., Mol Cell Biol 2013) is the stoichiometry
survey the whole batch rests on. None gives an affinity or a rate, so the
contact scales are borrowed from the KMT2A arm.

What this adds. l04_set1a assembles SETD1A with WDR5, the RAD module,
CXXC1 and WDR82 and writes H3K4me3 from the complete complex, and its own
note records that HCFC1 and the other interactors were left out as
unknown, not zero. This file supplies that one interactor, reusing the
geometry l04_kmt2a_men1_hcfc1 already built for HCF-1 on the KMT2A:menin
complex: one HCF-1 per complete complex, docking and release, and the
docked form carrying on as the catalyst at the unchanged SET-domain rate,
which is the assumption that arm states and this one inherits rather than
re-deriving.

Which free partner becomes limiting, and who sees it. Processed HCF-1,
the nuclear pool l03_hcfc1 declares and allocates. It is already drawn by
the GABP and NRF1 promoter coactivation that drives TFB1M and TFB2M
(l03_hcfc1, l03_tfb2m_promoter), by the KMT2A:menin complex
(l04_kmt2a_men1_hcfc1) and by THAP3 (l04_thap3), so an HCF-1 held on the
SET1A complex is one unavailable to all three: mitochondrial transcription
factor supply, the KMT2A-docked K4 writing and THAP3 occupancy all fall as
this contact rises. The complete SET1A complex gains its one allocation
policy with its declaration in l04_set1a for the draw this adds.

What the changed form does not do here. Because the docked complex writes
at the same rate, total K4me3 is unchanged by the partition itself; what
moves is where the complex sits and how much HCF-1 is left. The tether to
the Sin3 deacetylase that PMID 12670868 measured is the consequence worth
having and it is not modelled: this cell has SIN3A only inside named
promoter complexes, with no free pool to tether, so that step waits for an
owner of free Sin3. When it exists, the docked state here is the species
it should bind, and the pairing would couple K4 methylation to local
deacetylation, which is the point of the contact.

Supply HCF-1 and compare the docked and undocked SET1A complexes, K4me3,
the KMT2A-docked writer, THAP3 occupancy and TFB2M output. Illustrative,
not a prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l03_hcfc1 import hcf
from runs.contributions.l04_kmt2a_men1_hcfc1 import DockedK4Transfer, HcfDocking
from runs.contributions.l04_set1a import complete
from runs.contributions.l07_kmt2a import me2, sah, sam
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class Set1aHcfDocking(HcfDocking):
    source = (
        "R-HSA-9821486, PMID 12670868. One HCF-1 per complete SET1A "
        "complex, with the same contact and residence as the KMT2A arm. "
        "No measured affinity for either complex is available."
    )


class Set1aDockedTransfer(DockedK4Transfer):
    source = (
        "PMID 12670868 reports a tether, not a rate change, so the docked "
        "complex keeps the l04_set1a terminal transfer unchanged with the "
        "same open-fraction access and stays the retained catalyst."
    )


docked = cell.stock(nucleus, "setd1a_complex_hcfc1", U)
# Processed HCF-1 keeps its one policy in l03_hcfc1, the K4 states and SAM
# theirs in l07_kmt2a and l07_phf8, and the complete SET1A complex gains
# its one policy with its declaration in l04_set1a. Only release draws the
# docked state declared here.
parts: tuple[Component, ...] = (
    Set1aHcfDocking(scaffold=complete, partner=hcf, assembled=docked).named("l04b_set1a_hcfc1_docking"),
    Set1aDockedTransfer(enzyme=docked, substrate=me2, product=me3, donor=sam, spent=sah,
                        opened=ac.opened, closed=ac.closed).named("l04b_set1a_hcfc1_write_me3"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
