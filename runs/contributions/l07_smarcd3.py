"""Build a cardiac SMARCD3 complement and recruit it to NPPA.

Q6STE5 PMID 15525990 supports BAF60c coupling cardiac factors
to BRG1 in mouse development and cell assays. Choose a nuclear
SMARCD3 pulse distinct from hepatic S247P. Select the DPF3B-ARID1A
muscle branch with two SMARCC1 and one SMARCE1 and SMARCB1.
Use this as a conditional interpretation of the existing partner
and motor pools. Assume that remodeling transiently enhances the
joint GATA4-NKX2-5 footprint in a permissive cardiac cohort.

Replace a matched prebuilt muscle complement with its constituents.
Vary SMARCD3 at fixed SMARCD1. Follow canonical scaffold competition,
available BRG1, proANP processing and NPR1 output. Each enhanced
footprint retains both transcription factors and the promoter.
Charge one ATP for a local encounter and return the assembled motor.
No new SMARCA4 supply or additional bulk opening per encounter.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_muscle1222 as muscle, transcription as tx
from runs.contributions.l01_nppa_joint import joint, message
from runs.contributions.l07_cbaf_arid import arid1a
from runs.contributions.l07_lipobaf import FasnOpening, FasnEnhanced
from runs.contributions.l07_ncbaf import dimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smarcc import CoreStep, e1, b1
from runs.nuclear_inventory import cell, nucleus


class CardiacOpening(FasnOpening):
    source = "Borrow BAF60c FASN local opening 1/(U² T) and 2 T relaxation with dilute ATP and sites."


class NppaGain(FasnEnhanced):
    source = "Test twofold completion weight only while remodeled as for FASN, no reporter calibration."


d3, dpf, tri, tetra, core, selected, enhanced = states = tuple(cell.stock(nucleus, key, U) for key in (
    "cardiac_smarcd3", "cardiac_dpf3b", "smarcc1_pair_d3", "smarcc1_pair_d3_e1",
    "smarcc1_pair_d3_e1_b1", "smarcd3_core_arid1a", "nppa_gata4_nkx2_5_remodeled",
))
parts: tuple[Component, ...] = (
    *(CoreStep(scaffold=x, partner=y, assembled=z).named(f"cardiac_d3_step_{i}")
      for i, (x, y, z) in enumerate(((dimer, d3, tri), (tri, e1, tetra), (tetra, b1, core),
                                     (core, arid1a, selected), (selected, dpf, muscle.complement)))),
    *(RemodelerAccess(pool=s).named(f"cardiac_d3_access_{i}")
      for i, s in enumerate((tri, tetra, core, selected, muscle.complement))),
    CardiacOpening(enzyme=muscle.active, basal=joint, enhanced=enhanced,
                   atp=muscle.atp_c, adp=muscle.adp_c, pi=muscle.phosphate_c),
    NppaGain(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
             available=enhanced, message=message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
