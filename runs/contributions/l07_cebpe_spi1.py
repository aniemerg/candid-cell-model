"""PU.1 activates the CEBPE promoter, and PML IV brings it p300.

R-HSA-9617064: SPI1 (PU.1), PML isoform 4 and EP300 bind the promoter
of the CEBPE gene. Its reference is PMID 17562868.

Measured, and staged. Yoshida 2007 (PMID 17562868, Mol Cell Biol)
found C/EBPepsilon expression reduced in PML-deficient mice, showed
that PU.1 directly activates transcription of the C/EBPepsilon gene,
and showed that the type IV isoform of PML interacted with PU.1,
promoted its association with p300, and thereby enhanced PU.1-induced
transcription and granulocytic differentiation. So there are two
steps, not one: PU.1 on the promoter is already active, and PML IV
adds p300 to it. Both are built here, in that order.

Scope. The same paper's leukemia-associated PML-retinoic acid receptor
alpha fusion, which dissociates the PU.1/PML IV/p300 complex, is not
built: it is a disease-specific product with no stock, and this cell
keeps to ordinary physiology. Granulocytic differentiation is the
normal process the result concerns.

The promoter is the one l07_cebpe_rare already owns, so this is a
second input on one element rather than a second element. With the
retinoic acid response element of that file and the PU.1 site here
sharing a single footprint, the retinoid receptor and PU.1 are
mutually exclusive on it, which is a coarse single-footprint
assumption of the kind l07_foxa2 makes for CDH1 and not something the
sources address; the two inputs are known to act on the same gene, not
on the same base pairs. The message, its decay, the translation and
the C/EBPepsilon loss all stay with that file, so there is one owner
for each.

New stocks, and what they pool. Neither SPI1 nor PML has a stock
anywhere in this cell, so both are declared here with an optional
nuclear supply at zero and a 10 T free lifetime, the convention this
cell uses for conditional transcription factor pulses. PML IV is
treated as one available isoform-IV pool rather than as a body or a
SUMOylated species: PML nuclear body assembly, SUMOylation and the
other six isoforms are not resolved, and pooling a preassembled
functional species follows the precedent of the preassembled
RARalpha:RXRalpha pulse in l04_rxra and the MED12/13 module in
l07_mediator. What the pool absorbs is therefore everything about PML
except its availability to this interaction.

Model and rates, all borrowed. One PU.1 takes the vacant promoter with
the open-dependent 1/(U T) capture and 2 T residence of the other
single-factor promoters in this cell, and the occupied element
transcribes at the plain l04_mnt completion share, which is the direct
activation Yoshida reports. One PML IV and one p300 then join that
occupied element in one concerted step, reusing the composite binding
of l07_oct4_autoloop at 1/(U**2 T) with 2 T residence, which absorbs
the order Yoshida describes, PML IV first and p300 after; the enhanced
state transcribes at twice the plain share, the twofold weight borrowed
from l07_foxa2 by way of the coactivated template of
l07_pparg_coactivator. The paper gives no fold change, so the factor of
two is assumed and is the first number to revisit. All three partners
return intact on release.

What another component sees. Each occupied element withdraws one PU.1
and one vacant CEBPE promoter from the retinoid receptor route of
l07_cebpe_rare, so retinoid-driven and PU.1-driven output compete for
the same 0.001 U of locus weight. Each enhanced element withdraws one
p300 from the shared pool of l07_auts2, which the AUTS2 complex, the
CITED2 pair and its four promoters, the glycerol kinase exchange of
l07_fabp4_pparg_gk and the MITF-M K206 writer of l05_mitf all draw, and
which SIRT1 can now move into the repressed CRD1 form in
l07_sirt1_p300. So PML IV availability sets how much p300 this gene
takes from the rest of the cell, and a high SIRT1 state starves it. The
output joins the one CEBPE message, so it reaches C/EBPepsilon through
the existing translation and shares the ribosome pool.

Conditional on a myeloid context: PU.1 and PML IV both start absent
with supplies at zero, so nothing happens here in the generic baseline
and the retinoid arm is unchanged. Compare a PU.1 pulse with and
without PML IV at matched p300, and follow the occupied and enhanced
element, the CEBPE message and protein, the retinoid-bound fraction of
the same promoter, and the p300 the other users lose. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_cebpe_rare as gene, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_oct4_autoloop import CompositeBinding
from runs.contributions.l07_pparg_coactivator import CoactivatedTemplate
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Spi1Site(PromoterBinding):
    source = (
        "PMID 17562868: PU.1 directly activates the CEBPE gene. One PU.1 "
        "per promoter. Borrow the open-dependent 1/(U T) capture and 2 T "
        "residence used for the other single-factor promoters here. No "
        "affinity for this site was reported."
    )


class Spi1Output(MNTTemplate):
    source = (
        "PMID 17562868, direction only. The plain l04_mnt completion "
        "share per PU.1-occupied element, with processing and export "
        "folded into template arrival, as at the other promoters."
    )


class PmlCoactivation(CompositeBinding):
    source = (
        "PMID 17562868: PML IV interacted with PU.1 and promoted its "
        "association with p300. One PML IV and one p300 per occupied "
        "element, in one concerted step that absorbs the order of "
        "arrival. Keep the 1/(U**2 T) capture and 2 T residence of the "
        "POU5F1 composite. Both partners return on release."
    )


class PmlEnhancedOutput(CoactivatedTemplate):
    source = (
        "PMID 17562868 reports enhancement but no fold change. Borrow "
        "the twofold weight of l07_foxa2, as the coactivated PPARgamma "
        "promoter does, over the plain PU.1 share. Assumed, replaceable."
    )


spi1, pml4, bound, enhanced = (cell.stock(nucleus, key, U) for key in (
    "free_spi1", "available_pml_iv", "cebpe_spi1", "cebpe_spi1_pml_iv_ep300",
))
# PU.1 is drawn by promoter capture and by its loss, PML IV by the
# composite step and by its loss, and the PU.1-occupied element by its
# own release and by that step, so those three get their one policy
# each here. The enhanced state is drawn only by its own release. Free
# p300 keeps its policy in l07_auts2, and the vacant CEBPE promoter and
# the message keep theirs in l07_cebpe_rare.
parts: tuple[Component, ...] = (
    pt.synthesis(spi1, 0 * U / T, source="Conditional nuclear PU.1 supply in a myeloid context."),
    pt.degradation(spi1, 0.1 / T, source="Borrow the 10 T free transcription factor lifetime of MNT."),
    pt.synthesis(pml4, 0 * U / T, source="Conditional available PML isoform IV. Body assembly and "
                                         "SUMOylation are not resolved."),
    pt.degradation(pml4, 0.1 / T, source="Borrow the same 10 T free lifetime; bound PML IV is protected."),
    Access(pool=spi1).named("l07_free_spi1_access"),
    Access(pool=pml4).named("l07_available_pml_iv_access"),
    Access(pool=bound).named("l07_cebpe_spi1_access"),
    Spi1Site(free=spi1, vacant=gene.vacant, bound=bound, opened=ac.opened,
             closed=ac.closed).named("l07_cebpe_spi1_binding"),
    Spi1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=gene.message).named("l07_cebpe_spi1_output"),
    PmlCoactivation(first=pml4, second=p300, vacant=bound, bound=enhanced, opened=ac.opened,
                    closed=ac.closed).named("l07_cebpe_pml_iv_p300"),
    PmlEnhancedOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=enhanced, message=gene.message,
                      gain=2).named("l07_cebpe_pml_enhanced_output"),
)
# No PU.1, no PML IV and an unoccupied promoter at the start.
start: dict[Stock, Quantity] = {s: 0 * U for s in (spi1, pml4, bound, enhanced)}
