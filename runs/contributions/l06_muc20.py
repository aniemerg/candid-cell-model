"""Q8N307. At matched HGF and surface MET vary monomeric MUC20 and
compare SOS1 delivered to the shared HRAS GEF pool with GAB1 marks.
MUC20 holds the docking site of phospho-MET, so GRB2:SOS1 cannot
dock there, while GAB1 marking continues from the same receptor.

This file also adds the step MUC20 acts on, which the cell lacked:
phospho-MET docks one soluble GRB2:SOS1 and hands its SOS1 to the
HRAS GEF pool. Each MUC20-held or GRB2-docked unit is one HGF-bound
phospho-MET counted outside the free phospho-MET stock. Neither
form enters coated pits or reaches the paxillin relay while held,
an assumed limit of this pulse and not a reported effect.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_pik3r1 as gab
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_met_gab1 import MetGabSignal
from runs.contributions.l07_egfr_mek2 import soluble, gef
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_srpx2 import marked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MetGrbRelay(Component):
    source = (
        "Reactome R-HSA-8851805 (MET activates RAS signaling) and "
        "Ponzetto 1994 Cell 77:261, GRB2 binds the phosphorylated "
        "multifunctional docking site of MET. No rate is taken from "
        "either. Borrowed from the EGFR relay in l07_egfr_mek2: one "
        "pooled GRB2:SOS1 cargo per site, 1/(U T) capture, 1 T reset "
        "and membrane retention of the delivered SOS1 in the shared "
        "HRAS GEF pool, which owns exchange and loss. No extra ATP: "
        "the l10_srpx2 mark already pools the docking tyrosines."
    )
    receptor: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * receptor * soluble,
                    per_cycle=[move(1, receptor, docked), spend(1, soluble)], publish_extent=True)
    release = cycle(rate=reset * docked,
                    per_cycle=[move(1, docked, receptor), form(1, delivered)], publish_extent=True)


class DockingSiteScreen(TransContact):
    source = (
        "PMID 15314156 (Higuchi 2004, transfected cultured cells) the "
        "MUC20 C terminus associates with the MET multifunctional "
        "docking site, prevents GRB2 recruitment and attenuates "
        "HGF-induced MAPK activation, while Gab1 and PI3K dependent "
        "responses persist. As recalled from that abstract, MUC20 "
        "oligomers do not bind, so only monomeric surface MUC20 is "
        "counted. No affinity is reported. Assumed 1:1, 1/(U T) "
        "capture and 2 T residence from the borrowed contact class. "
        "The paper also finds association before ligand. That idle "
        "pairing carries no signal here and is folded into capture "
        "at the phospho-MET stage."
    )


class ScreenedGabSignal(MetGabSignal):
    source = (
        "PMID 15314156 Gab1 route unaffected by MUC20. Reuse the "
        "l06_met_gab1 unit-input 1/T mark for MUC20-held and for "
        "GRB2-docked phospho-MET so that neither docking state "
        "changes GAB1 access by construction. One ATP per mark."
    )


# Owned here: monomeric surface MUC20, its MET-held form and the
# GRB2:SOS1-docked MET. Phospho-MET, GRB2:SOS1, the HRAS GEF and GAB1
# keep their owners and policies (marked_access in l10_srpx2,
# recruitable_grb2_sos1_access, available_gab1_access).
muc = cell.stock(cytosol, "surface_monomeric_muc20", U)
held = cell.stock(cytosol, "phospho_met_hgf_muc20", U)
docked = cell.stock(cytosol, "phospho_met_hgf_grb2_sos1", U)
parts: tuple[Component, ...] = (
    MetGrbRelay(receptor=marked, soluble=soluble, docked=docked,
                delivered=gef).named("l06_met_grb2_sos1_relay"),
    DockingSiteScreen(receptor=muc, sites=marked, occupied=held).named("l06_muc20_met_docking_screen"),
    *(ScreenedGabSignal(receptor=state, adaptor=gab.adaptor, site=gab.site, atp=gab.atp_c,
                        adp=gab.adp_c).named(label)
      for state, label in ((held, "l06_muc20_held_met_gab1"), (docked, "l06_met_grb2_docked_gab1"))),
    Access(pool=muc).named("l06_muc20_surface_access"),
    synthesis(muc, 0 * U / T, source="Optional epithelial MUC20 supply. No Translation makes it yet."),
    degradation(muc, 0.1 / T, source="Assume 10 T free surface lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {muc: 0 * U, held: 0 * U, docked: 0 * U}
