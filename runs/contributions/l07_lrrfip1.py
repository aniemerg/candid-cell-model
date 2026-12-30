"""Competing PDGFA promoter states supply the existing ER chain pool.

Q32MZ4 GO:0001227 IDA 456289 supports repressor activity. PMID 10364563,
human PDGF-A promoter and vascular cell assays, reports overlapping GCF2
and Sp1/Egr-1 sites and reduced endogenous expression. Use an optional
vascular context and represent the basal Sp1 route alone. Assume mutually
exclusive occupancy with matched rates to isolate competition. Active
promoters allocate at most 0.001 U of background Pol II weight.

Supply 1 U available Sp1 with or without 1 U LRRFIP1. Assume rapid export
and short isoform processing into the existing ER cohort. The completed
translation extent adds to the input balance of A + 2 AA + AB across
all downstream compartments. No extra ER supply or ribosome pool.
"""

from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l02_pdgfa, l04_mnt, l04_nkx28, transcription as tx, translation as tr
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class VascularBinding(l04_nkx28.PromoterBinding):
    source = "PMID 10364563. Borrow AFP chromatin gating and 2 T residence."


class ChainTranscript(l04_mnt.MNTTemplate):
    source = "PMID 10364563. Assume the responsive weight scales with Sp1 occupancy."


sp1 = cell.stock(nucleus, "available_sp1", U)
repressor = cell.stock(nucleus, "available_lrrfip1", U)
vacant = cell.stock(nucleus, "pdgfa_vacant", U)
active = cell.stock(nucleus, "pdgfa_sp1", U)
masked = cell.stock(nucleus, "pdgfa_lrrfip1", U)
message = cell.stock(cytosol, "pdgfa_mrna", U)
inactive = cell.stock(cytosol, "pdgfa_inactive_mrna", U)
engaged = cell.stock(cytosol, "pdgfa_ribosomes", U)
start: dict[Stock, Quantity] = {
    sp1: 0 * U, repressor: 0 * U, vacant: 0.001 * U, active: 0 * U, masked: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}
activate = VascularBinding(
    free=sp1, vacant=vacant, bound=active, opened=ac.opened, closed=ac.closed,
).named("pdgfa_sp1_binding")
repress = VascularBinding(
    free=repressor, vacant=vacant, bound=masked, opened=ac.opened, closed=ac.closed,
).named("pdgfa_repression")
template = ChainTranscript(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    available=active, message=message,
)
translate = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=l02_pdgfa.a,
).named("translate_pdgfa")
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=vacant).named("pdgfa_access"), activate, repress, template,
    # The PDGFA site here, the CDH1 site of l07_sp1 and the TGFBR3
    # promoter of l07_tgfbr3_sp1 all draw available Sp1. Its one policy
    # is the available_sp1_access of l07_sp1.
    tr.MessageDecay(message=message, inactive=inactive).named("pdgfa_decay"), translate,
)

parts = (*parts, *shared_draws(sp1))
