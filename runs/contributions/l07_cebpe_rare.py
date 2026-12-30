"""A retinoid-gated RARE drives CEBPE from the shared RARA:RXRA pair.

R-HSA-9617067: all-trans retinoic acid binds RARA:RXRA at the promoter
of the CEBPE gene. Its reference is PMID 10330422.

Measured, human, with a mapped element. Park 1999 (PMID 10330422, J
Clin Invest) found C/EBPepsilon rapidly induced during granulocytic
differentiation after retinoic acid, placed the induction on the
RARalpha pathway, and showed by reporter assay that CEBPE
promoter/enhancer activity rose in a retinoid-dependent fashion
through the retinoic acid response element present in the CEBPE
promoter region. Forced C/EBPepsilon expression reproduced features of
terminal granulocytic differentiation. In retinoid-resistant lines the
gene was not induced, or only at retinoic acid at or above 10**-6 M.

Scope, stated because the measurements come from leukemia lines. The
experiments used the NB4 and U937 lines and compared PML/RARalpha with
PLZF/RARalpha fusions. What is modelled here is only the ordinary
physiology those experiments establish: a retinoic acid response
element in the CEBPE promoter, read by the preassembled
RARalpha:RXRalpha pair this cell already carries, and granulocytic
differentiation as the normal process retinoid signalling drives. No
fusion receptor, no resistance mechanism and nothing disease-specific
is built.

How the ligand is read, and why not as a bound species. This cell has
no retinoate-bound receptor state anywhere: l10_aldh1a3 makes
all-trans retinoate and then reads it as a concentration with a 0.1 U
midpoint, and l07_rarb, l10_rara_sumo2 and l09_prame all read the same
pool without consuming it. The gate here follows that convention, so
the event's binding step appears as a ligand-dependent output from the
receptor-occupied element rather than as a distinct liganded state.
That is a simplification of the event as Reactome writes it, and it is
the one choice here that another author might make differently.

One number that does line up. l10_bco1 records this cell's retinoid
scale as 10 micromolar per U, so the borrowed 0.1 U midpoint is 1
micromolar, the same order as the 10**-6 M at which Park reports
induction returning in resistant lines. That is a consistency check
against the one concentration the source gives, not a calibration: the
resistant-line threshold is not a normal half-maximal value, and no
dose-response was read.

Reuse. The element takes the receptor through the ReceptorBinding of
l04_rxra, which is the open-dependent promoter contact of l04_nkx28, so
the CEBPE and RARB2 elements differ only in their gate and weight, and
the output keeps the l04_mnt completion share with the retinoid factor
multiplying it. Allocate 0.001 U of the 1 U background locus weight, as
at the other single promoters; it absorbs the unmeasured Pol II share
of this gene. Message decay, ribosome loading and the 10 T free
transcription factor lifetime are the standard ones this cell uses.

What another component sees. The element draws the preassembled
RARalpha:RXRalpha pair, whose one policy sits with l10_rara_sumo2, so
CEBPE, the RARB2 element of l04_rxra and that SUMO2 route now compete
for it; with more CEBPE occupancy, fewer RARB2
elements are filled, less p300 is recruited there and less RARB2 RNA is
made. The gate reads the same all-trans retinoate that ALDH1A3
produces and that the RARalpha SUMO2 route and PRAME read, so retinal
supply reaches this gene. The message draws the shared ribosome pool
and the output draws productive Pol II against the ACTB and ALDH2
background.

Where it stops. C/EBPepsilon's own target genes are not in this cell:
CSF3R, the granulocyte markers Park measured and the SPI1 and PML
partners of the neighbouring events have no stock, so the protein here
accumulates, turns over and is counted, and does nothing else. That is
unknown, not zero, and it is the obvious next step for whoever adds a
granulopoiesis target. Dimerisation with the C/EBPalpha of l04_cebpa or
the C/EBPbeta of l04_cebpb is plausible for a bZIP family member but is
not established by this source, so no partner is assigned.

Conditional on a retinoid-exposed myeloid context: the receptor pulse
of l04_rxra and the retinal input of l10_aldh1a3 are both optional and
start at zero, so the element is empty and the gate is shut in the
generic baseline. Compare matched receptor supply across retinoate low
and high, and follow the message, C/EBPepsilon, the RARB2 element and
its p300 recruitment, and the receptor the two elements share.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_rxra as rxr, transcription as tx, translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh1a3 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CebpeRare(rxr.ReceptorBinding):
    source = (
        "PMID 10330422 for a retinoic acid response element in the CEBPE "
        "promoter. Keep the open-dependent 1/(U T) capture and 2 T "
        "residence of the RARB2 element, so the two differ only in gate "
        "and weight. No affinity for this element was found."
    )


class RetinoidGatedOutput(Component):
    source = (
        "PMID 10330422: promoter activity rises with retinoid through "
        "this element. The l04_mnt completion share per occupied "
        "element, multiplied by a saturating read of all-trans "
        "retinoate with the 0.1 U midpoint of l10_aldh1a3, which is 1 "
        "micromolar on the 10 micromolar per U retinoid scale of "
        "l10_bco1. The ligand is read, not consumed, as everywhere else "
        "in this cell's retinoid routes. Processing and export are "
        "folded into template arrival."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    midpoint = parameter(0.1 * U, within=(0.001, 1000))
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * available * ligand / (midpoint + ligand)
        / (actb + aldh2 + 1 * U),
        publish_total=True,
    )


vacant = cell.stock(nucleus, "cebpe_rare_vacant", U)
bound = cell.stock(nucleus, "cebpe_rare_rar_rxr", U)
factor = cell.stock(nucleus, "free_cebpe", U)
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "cebpe_mrna", "cebpe_inactive_mrna", "cebpe_ribosomes",
))
# The preassembled receptor keeps its one policy in l10_rara_sumo2,
# which shares it with the RARB2 element, and all-trans retinoate its
# declaration in l10_aldh1a3 and is only read here. The occupied
# element is drawn by receptor release alone, the message by its decay
# and C/EBPepsilon by its loss, so none of those needs a policy. The
# vacant element is drawn by receptor capture here and by PU.1 capture
# in l07_cebpe_spi1, so its one policy sits here with its owner.
parts: tuple[Component, ...] = (
    CebpeRare(free=rxr.receptor, vacant=vacant, bound=bound, opened=ac.opened,
              closed=ac.closed).named("l07_cebpe_rare_binding"),
    Access(pool=vacant).named("l07_cebpe_promoter_access"),
    RetinoidGatedOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=bound, ligand=acid, message=message).named("l07_cebpe_rare_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_cebpe_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=factor).named("l07_translate_cebpe"),
    pt.degradation(factor, 0.1 / T,
                   source="Borrow the 10 T free transcription factor lifetime used for MNT, "
                          "FOXA2 and KLF4. No C/EBPepsilon measurement was found."),
)
# 0.001 U of the 1 U background locus weight, as at the other single
# promoters. Element vacant, no message and no factor yet.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (bound, factor, message, inactive, engaged)},
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=factor).named("bl_l07_cebpe_rare_factor_access"),
)
