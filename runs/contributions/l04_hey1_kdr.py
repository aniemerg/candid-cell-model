"""HEY1 holds Sp1-occupied KDR promoters in a repressed state.

Reactome R-HSA-9979297 (release 99, nucleoplasm): HEY1 + SP1 + KDR
gene -> HEY1:SP1:KDR gene, preceded by NOTCH1-stimulated HEY1
transcription (R-HSA-9979302). Holderfield et al. 2006 (Biochem
Biophys Res Commun 346:637, PMID 16782059), endothelial cells:
HESR1 (HEY1) represses the VEGFR2 promoter without E-box binding,
reaching it through GC-box (Sp1-like) factors, and needs the
initiator of this TATA-less promoter. bHLH and Orange domains
suffice. The abstract gives no rate, affinity or fold change.

Model, for an optional endothelial context. Supply 0.001 U of
accessible KDR GC-element equivalents (zero by default, as for other
context cohorts). Shared nuclear Sp1 (l07_lrrfip1, one pool across
PDGFA, CDH1, CDH11, CCND1, FASN and MIER1 sites) occupies them and
templates the existing KDR message of l07_smad2_mixl1, so translation,
Sec61 entry and the immature VEGFR2 seen by RNF121 and PDCL3 follow
without new supply. HEY1 binds only Sp1-occupied sites. The held
state keeps its Sp1 and makes no message.

HEY1 itself now comes from the existing nuclear HEY1 RNA of l04_nfix
(NFI, ATXN1 and PTOV1/RBPJ act on that promoter): export, message
decay, translation and first-order loss. Export drains the nuclear
pool, as l05_mir10b does for CDH1. Use the published transcription
total for cumulative HEY1 output.

What limits. At promoter scale the sites limit, not either protein.
When competing promoters or Sp1 loss lower free Sp1, occupancy and
KDR output fall, and HEY1 has fewer occupied sites to hold. Each held
site withdraws one Sp1 from the other promoters for its residence.
Sum vacant + occupied + held for sites.

Assumed. One HEY1 unit per site, with dimer or HES partner
stoichiometry unresolved. SP3 and corepressors are not separated.
Rates are in U and T and borrowed as noted. The MIXL1 footprint of
l07_smad2_mixl1 is a separate cohort. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nfix import rna
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_lrrfip1 import sp1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad2_mixl1 import message as kdr_message
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class GcElementBinding(PromoterBinding):
    source = (
        "R-HSA-9979297 and PMID 16782059: Sp1-like factors at the KDR "
        "GC element. Borrow the PDGFA Sp1 values of l07_lrrfip1, "
        "1/(U T) accessible encounter and 2 T residence, with the "
        "shared chromatin gate."
    )


class HeyHold(NucleosomeContact):
    source = (
        "PMID 16782059: HEY1 reaches the promoter through the GC-box "
        "factor, not DNA. One HEY1 unit per Sp1-occupied site. Assume "
        "the 1/(U T) contact and 2 T residence used for other nuclear "
        "readers. No measured affinity. Sp1 stays while HEY1 is bound."
    )


class OccupiedKdr(MNTTemplate):
    source = (
        "PMID 16782059, direction only. Sp1-occupied sites without HEY1 "
        "take the small Pol II completion share of l04_mnt. Held sites "
        "contribute nothing, an upper bound on repression."
    )


class HeyExport(Component):
    source = (
        "Assume first-order export and processing of nuclear HEY1 RNA "
        "at 1/T, the value l05_mir10b uses for CDH1. Not measured."
    )
    nuclear: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    export = parameter(1 / T, nonnegative=True)
    leave = flow(source=nuclear, target=message, rate=export * nuclear, publish_total=True)


site, occupied, held, hey1 = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "kdr_gc_site", "kdr_gc_sp1", "kdr_gc_sp1_hey1", "free_hey1",
))
hey_message, hey_inactive, hey_busy = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "hey1_mrna", "hey1_inactive_mrna", "hey1_ribosomes",
))
parts: tuple[Component, ...] = (
    GcElementBinding(free=sp1, vacant=site, bound=occupied, opened=ac.opened,
                     closed=ac.closed).named("l04_kdr_gc_sp1_binding"),
    HeyHold(reader=hey1, free=occupied, bound=held).named("l04_kdr_gc_hey1_hold"),
    OccupiedKdr(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=kdr_message).named("l04_kdr_gc_template"),
    HeyExport(nuclear=rna, message=hey_message).named("l04_hey1_export"),
    tr.MessageDecay(message=hey_message, inactive=hey_inactive).named("l04_hey1_decay"),
    # Translation is the one source of HEY1. Assume rapid nuclear arrival.
    tr.Translation(message=hey_message, free=tr.free, engaged=hey_busy,
                   product=hey1).named("l04_hey1_translation"),
    degradation(hey1, 0.5 / T, source=(
        "Assume a 2 T lifetime for free HEY1, shorter than the 10 T used "
        "for other free factors because Hes/Hey repressors are short-lived "
        "(HES1 about 22 min in mouse cells, Hirata et al. 2002, Science "
        "298:840, a paralog borrowed for direction only). Held HEY1 is exempt."
    )),
    # One policy per stock owned here that two processes draw on. Sp1
    # release and HEY1 capture draw occupied sites. Capture and loss draw HEY1.
    RemodelerAccess(pool=occupied).named("l04_kdr_gc_sp1_access"),
    RemodelerAccess(pool=hey1).named("l04_free_hey1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear_states, *cytosolic_states)}
