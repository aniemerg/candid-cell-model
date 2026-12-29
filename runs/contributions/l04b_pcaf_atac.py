"""Let PCAF take the ATAC partner module too, so the two acetyltransferases
in this cell compete for one complement instead of only GCN5 using it.

Reactome R-HSA-9677051 "Formation of the PCAF-ATAC complex" (human
release 99, in R-HSA-9772755 Formation of WDR5-containing
histone-modifying complexes), the sibling of R-HSA-9677050 for the GCN5
form, with DR1, KAT14, MBIP, SGF29, TADA3 and ZZZ3 in the annotated
complex.

Measured context. PMID 18838386 (Wang et al., J Biol Chem 2008) is the
reason this arm exists: human ATAC is a GCN5/PCAF-containing acetylase
complex, so KAT2B occupies the same module that KAT2A does rather than
having one of its own, and the same paper describes its NC2-like histone
fold module, the DR1-containing part, contacting TBP. PMID 19103755
(Guelman et al., Mol Cell Biol 2009) shows the double-acetyltransferase
complex is essential for mammalian development. Neither reports an
affinity, a partition constant or a rate, so the exchange and transfer
scales here are borrowed from the GCN5 arm.

What this adds. l07_atac models the GCN5 side as a reversible swap of
KAT2A between its SAGA partners and a lumped TADA2A-containing ATAC
complement, and acetylates H3K14 from the assembled form. PCAF had no
ATAC form at all: l07_pcaf holds it only as the KAT2B-SAGA enzyme. This
file gives it the same swap on the same complement pool, so the question
the event asks is answered by the pool itself: the TADA2A-containing
complement is what limits, and with both enzymes drawing on it, supplying
ATAC partners no longer simply converts GCN5. Free complement gained by
one enzyme is complement denied the other, and each swap also returns a
TADA2B-containing SAGA complement, which is counted separately for the
two enzymes because the SAGA modules they leave behind are not the same
proteins.

How it affects the next use of the product. The assembled PCAF-ATAC form
acetylates the same shared H3K14 pool as the GCN5-ATAC and the
TAF-engaged SAGA enzymes, drawing one acetyl-CoA and returning one CoA
per mark, so more ATAC partner input now raises K14 acetylation through
two routes instead of one and spends more of the shared donor. The K14ac
that results is the pool the bromodomain readers in this cell draw on, so
the downstream effect is their recruitment, not a new output.

Assumed and lumped. The complement stays lumped as in l07_atac: DR1,
KAT14, MBIP, SGF29, TADA3 and ZZZ3 are not resolved into subunits here,
and TADA3 in particular exists in this cell only inside the TFF1 promoter
complex of l07_tada3, so no subunit-level competition is claimed. The
NC2-like module's TBP contact is not modelled. The transfer scale is the
same 6/10 peptide-to-chromatin estimate the GCN5 arm borrows, applied to
KAT2B without a separate measurement, which is recorded as a borrowed
value rather than a measured one: if the two enzymes differ in the
complex, this is the parameter to replace. The complement pool gains its
one allocation policy with its declaration in l07_atac for the draw this
adds.

At matched ATAC partner input compare K14ac, the two assembled ATAC
forms, the SAGA enzymes they leave and acetyl-CoA use. Illustrative, not
a prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_atac import AtacTransfer, GcnExchange, partners
from runs.contributions.l07_pcaf import pcaf
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.contributions.l07_tftc import k14_ac, k14_free
from runs.nuclear_inventory import cell, nucleus


class PcafExchange(GcnExchange):
    source = (
        "PMID 18838386 for PCAF in ATAC. Same 1/(U T) effective encounter "
        "both ways as the GCN5 swap, with no measured difference between "
        "the two enzymes for this module."
    )


class PcafAtacTransfer(AtacTransfer):
    source = (
        "PMID 18838386 and PMID 19103755 for ATAC as a double "
        "acetyltransferase complex. Borrow the GCN5-ATAC 6/10 scaling "
        "unchanged for KAT2B; no KAT2B-specific efficiency in the complex "
        "is available."
    )


released, active = (cell.stock(nucleus, key, U) for key in (
    "tada2b_saga_complement_from_kat2b", "active_kat2b_atac",
))
# KAT2B keeps its one policy in l07_pcaf, acetyl-CoA, CoA and the K14
# states theirs in l07_saga and l07_tftc, and the ATAC complement gains
# its one policy with its declaration in l07_atac. Of the two stocks
# declared here, only the reverse swap draws either.
parts: tuple[Component, ...] = (
    PcafExchange(original=pcaf, released=released, catalyst=partners,
                 assembled=active).named("l04b_pcaf_atac_exchange"),
    PcafAtacTransfer(enzyme=active, donor=acetyl_coa, acceptor=k14_free, product=k14_ac,
                     coa=coa, activity=0.18 / (U * U * T)).named("l04b_pcaf_atac_k14"),
)
start: dict[Stock, Quantity] = {released: 0 * U, active: 0 * U}
