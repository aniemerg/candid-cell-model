"""A NOTCH ternary element makes PBX1, the partner NANOG was missing.

R-HSA-9021412: PBX1 gene expression is stimulated by NOTCH3. Its
reference is PMID 18974129.

Measured. Park 2008 (PMID 18974129, Cancer Res) identified Pbx1 as a
Notch3 target gene in ovarian cancer. The context is a tumour cell
line, and what is taken from it is the ordinary relation it
establishes, that the NOTCH intracellular domain drives this gene; no
mutant or amplified form is built, and no element position, occupancy
or fold change is available, so the element is asserted in the shape
Reactome gives. The event lists MAML2, MAML3 and MAMLD1 as the
mastermind members, as its siblings do.

Why this gene is worth having. l07_nanog_promoter records PBX1 as
unknown rather than zero: Chan 2009 (PMID 19522013) found PBX1 on a new
upstream enhancer and the proximal promoter of NANOG, and cooperating
with OCT4 and SOX2 there, but PBX1 had no pool anywhere in this cell,
so that arm could not be built. This file gives it one. The NANOG arm
itself is deliberately not added in the same change: it needs a further
state on an element whose weights are already set, and it belongs with
the NANOG author's next pass rather than being bolted on here. Until
then PBX1 accumulates, turns over and is counted, which is honest about
where the chain stops.

Model. One assembled NICD1:RBPJ:MAML1 ternary of l05_notch3, the same
species that docks the promoter in that file and that the HES1 and HES5
routes of l07_maml2, l07_maml3 and l04_hes5_notch compete for, takes a
0.001 U PBX1 element with the 1/(U T) capture and 2 T residence this
cell uses for ternary docking, and the occupied element takes the small
l04_mnt completion share with processing and export folded into template
arrival. MAML2 and MAML3 ternaries exist in this cell and would dock the
same way; only the MAML1 species is used here, so the choice of
coactivator is narrower than the event allows, and MAMLD1 has no stock.
NOTCH3 itself is not separated from NOTCH1: l05_notch3 supplies one
released domain for both, as its own file records, so the receptor
identity is pooled and the measured NOTCH3 specificity is not
represented.

What another component sees. Each occupied element withdraws one
ternary, and with it one released domain, one RBPJ and one MAML1, from
the HES1 promoter, the paired HES5 site and the NOTCH3 route's own
promoter, all drawing that pool under the partition policy l05_notch3
carries; so HES1 and HES5 output fall as this element fills, and the
NOTCH2 ternary of l07_hes1_nicd2 gains ground at HES1 by comparison.
The message draws the shared ribosome pool and the output draws
productive Pol II against the ACTB and ALDH2 background. Standard
message decay and a 10 T free lifetime, borrowed from the other free
transcription factors here, keep the new pool bounded; no PBX1
measurement sets either.

Conditional on a context that releases the domain: the NOTCH input of
l05_notch3 is optional and absent by default, so nothing is transcribed
here in the generic baseline. Compare a released-domain pulse with none
at fixed RBPJ and MAML1, and follow the occupied element, the message,
free PBX1, and the HES1 and HES5 output that lose the ternary.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_notch3 as notch, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TernaryPbxSite(NucleosomeContact):
    source = (
        "R-HSA-9021412 with PMID 18974129: PBX1 is a NOTCH3 target. One "
        "assembled ternary per promoter, at the 1/(U T) capture and 2 T "
        "residence this cell uses for ternary docking at HES1 and HES5. "
        "No affinity or element for PBX1 was reported."
    )


class PbxOutput(MNTTemplate):
    source = (
        "PMID 18974129, direction only. The small l04_mnt completion "
        "share per occupied element, with processing and export folded "
        "into template arrival, as at the other ternary promoters."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in ("pbx1_element_vacant", "pbx1_nicd_rbpj_maml1"))
factor = cell.stock(nucleus, "free_pbx1", U)
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "pbx1_mrna", "pbx1_inactive_mrna", "pbx1_ribosomes",
))
# The assembled ternary keeps the partition policy that l05_notch3
# carries with it, and is only drawn here. The vacant element is drawn
# by docking alone, the occupied element by its release alone and the
# message by its decay. Free PBX1 is drawn only by its loss for now, so
# its policy is not needed yet; it is placed here, with the owner, so
# that the first consumer of the pool adds none of its own.
parts: tuple[Component, ...] = (
    TernaryPbxSite(reader=notch.complexed, free=vacant, bound=bound).named("l07_pbx1_ternary_site"),
    PbxOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message).named("l07_pbx1_ternary_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_pbx1_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=factor).named("l07_translate_pbx1"),
    pt.degradation(factor, 0.1 / T,
                   source="Borrow the 10 T free transcription factor lifetime used for MNT, "
                          "FOXA2 and KLF4. No PBX1 measurement was found."),
    Access(pool=factor).named("l07_free_pbx1_access"),
)
# 0.001 U of the 1 U background locus weight, as at the other single
# promoters. Element vacant, nothing made yet.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (bound, factor, message, inactive, engaged)},
}
