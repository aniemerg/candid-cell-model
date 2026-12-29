"""BMP-responsive human cell scenario. Ishida et al., JBC 2000
PII S002192581830454X, mouse Smad6 promoter binding and reporter
responses to BMP Smads. Transfer this inducible component to human
SMAD6. Require the l07_smad CBP-loaded complex as a hypothesis.
The resulting inhibitor acts on activated ALK2 in l09_ube2o.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_smad import bound
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_ube2o import smad6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class InhibitorPromoter(PromoterBinding):
    source = (
        "One assembled CBP complex per responsive promoter equivalent. "
        "Borrow AFP chromatin gating and 2 T residence. Bound promoter "
        "retains two phospho-SMAD1, one SMAD4 and one CBP."
    )


class InhibitorOutput(MNTTemplate):
    source = (
        "Use 0.001 U background locus weight as for the SMAD reporter. "
        "Lump processing and export into Pol II completion. Count only "
        "induced transcripts, with no additional basal protein source."
    )


vacant = cell.stock(nucleus, "available_smad6_promoter", U)
occupied = cell.stock(nucleus, "smad6_promoter_smad1_smad4_cbp", U)
message = cell.stock(cytosol, "smad6_mrna", U)
inactive = cell.stock(cytosol, "inactive_smad6_mrna", U)
engaged = cell.stock(cytosol, "smad6_ribosomes", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=bound).named("smad1_smad4_cbp_access"),
    # The CBP complex here and RUNX2 (l04_smad6_runx2) both draw the vacant promoter.
    RemodelerAccess(pool=vacant).named("available_smad6_promoter_access"),
    InhibitorPromoter(free=bound, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed),
    InhibitorOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=occupied, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("smad6_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=smad6).named("smad6"),
    degradation(smad6, 0.1 / T, source="Assume 10 T free lifetime. Protect ALK2-bound inhibitor."),
)
# Compare late ALK2 occupancy at matched BMP input with and without
# responsive loci. Count free, receptor-bound and monoubiquitinated SMAD6.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}
