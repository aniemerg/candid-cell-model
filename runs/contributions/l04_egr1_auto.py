"""EGR1 and NAB corepressors close a loop on the EGR1 gene.

Reactome R-HSA-9613202 (release 99, nucleoplasm): EGR1 with NAB1 or
NAB2 binds the EGR1 gene, in NGF-stimulated transcription. Svaren et
al. 1996 (Mol Cell Biol 16:3545, PMID 8668170): NAB2 is a corepressor
of EGR1 (NGFI-A) and is itself induced by stimulation. Kumbrink et
al. 2010 (J Cell Biochem, PMID 20506119): EGR proteins activate NAB2,
a negative feedback loop. The other event references concern NAB in
myelination (PMID 16136673) and NAB2 contact with CHD4 (PMID
16574654), used in l04_id2_egr2. No rate or occupancy is taken.

Already present. EGR1 nuclear message arrived only as a supplied
pulse (l04_adarb2) before ADAR3 hold, TAP export and translation
into mobile nuclear EGR1 (l09_midn). EGR1 induces NAB2 at its
promoter and NAB2 masks EGR1 there (l07_nab2). NAB1 masks EGR1 on
the EP300 reporter (l04_nab1). No EGR1 gene existed, so the loop was
open.

Model, for an optional stimulated context. Supply 0.001 U of
responsive EGR1 promoter equivalents (zero by default). Open and
EGR1-occupied promoters template EGR1 nuclear message at a basal
weight. Induced loading by marked CREB1 and SRF is in l04_egr1_sre. Mobile
EGR1 occupies its own promoter. One NAB1 or one NAB2 then masks the
occupied promoter, which stops templating until the mask leaves.

What limits. Early on EGR1 itself is scarce, so the gene runs
unmasked apart from constitutive NAB1. As translated NAB2
accumulates it becomes the partner that sets repression, with the
delay of its own expression. Masked promoters hold one EGR1 away
from MIDN delivery, the NAB2 promoter and the EP300 reporter, and
the same NAB pools are drawn by those sites. Less EGR1 message then
reaches ADAR3, TAP and the ribosomes. Sum open + occupied + masked
for the promoter cohort.

Assumed. EGR1 alone leaves the stimulated output unchanged, since
its sign at its own promoter without NAB is not established here.
Masked promoters give no output, an upper bound. Equal NAB1 and NAB2
contact values, borrowed from their existing masks. No tested
behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_nab1 as one, l07_nab2 as two, transcription as tx
from runs.contributions.l04_adarb2 import targets
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_midn import mobile
from runs.nuclear_inventory import cell, nucleus


class OwnPromoterBinding(PromoterBinding):
    source = (
        "R-HSA-9613202. One EGR1 per responsive promoter. Borrow the "
        "1/(U T) accessible encounter and 2 T residence EGR1 has at "
        "the NAB2 site in l07_nab2, with the shared chromatin gate."
    )


class OwnPromoterMask(one.EGRMask):
    source = (
        "R-HSA-9613202, PMID 8668170. One NAB unit per promoter-bound "
        "EGR1. Match the existing NAB masks: 1/(U T) and 2 T residence. "
        "Masked EGR1 stays on the promoter."
    )


class StimulatedOutput(Component):
    source = (
        "Assume open and EGR1-occupied promoters share the small Pol II "
        "completion share of l04_mnt as basal output. Induced output "
        "is in l04_egr1_sre. Product is nuclear EGR1 RNA."
    )
    opened_gene: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * (opened_gene + occupied) / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


gene, occupied, by_nab1, by_nab2 = states = tuple(cell.stock(nucleus, key, U) for key in (
    "egr1_gene_responsive", "egr1_gene_egr1", "egr1_gene_egr1_nab1", "egr1_gene_egr1_nab2",
))
parts: tuple[Component, ...] = (
    OwnPromoterBinding(free=mobile, vacant=gene, bound=occupied, opened=ac.opened,
                       closed=ac.closed).named("l04_egr1_own_promoter"),
    OwnPromoterMask(repressor=one.nab1, exposed=occupied, masked=by_nab1).named("l04_egr1_gene_nab1_mask"),
    OwnPromoterMask(repressor=two.chain, exposed=occupied, masked=by_nab2).named("l04_egr1_gene_nab2_mask"),
    StimulatedOutput(opened_gene=gene, occupied=occupied, productive=ac.productive,
                     actb=tx.actb_available, aldh2=tx.aldh2_available,
                     message=targets["egr1"][0]).named("l04_egr1_gene_output"),
    # EGR1 release and both masks draw the occupied promoter, owned here.
    # Mobile EGR1, NAB2 and NAB1 keep their policies with their owners.
    RemodelerAccess(pool=occupied).named("l04_egr1_gene_egr1_access"),
    # EGR1 binding and CREB1/SRF loading (l04_egr1_sre) both draw open promoters.
    RemodelerAccess(pool=gene).named("l04_egr1_gene_responsive_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
