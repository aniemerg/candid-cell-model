"""Conditional neuronal TrkC response. Vary receptor at fixed mature
NT-3 dimers. Count two chains and one ligand dimer in each assembled
state including PLCG1-bound receptor. Follow IP3 via the FLT1 product.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pdgfrb import BetaReceptor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_flt1 import free, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrkCResponse(BetaReceptor):
    source = (
        "Q16288 RHEA:10596, PMID 7657612 fibroblast expression study "
        "supports NT-3-dependent docking-site phosphorylation and PLC "
        "gamma recruitment for full-length TrkC without kinase inserts. "
        "Borrow l01_pdgfrb ligand-dimer capture 0.5/(U² T), one "
        "representative docking mark per pair, 1/(U T) docking and "
        "ATP transfers and 1/T escape. Buffer protons, ignore other "
        "autophosphorylation and endocytosis during this early pulse."
    )


ligand, receptor, dimer, marked, bound = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "external_mature_nt3_dimer", "surface_trkc", "nt3_trkc_pair",
        "nt3_trkc_plc_docking_ready", "nt3_trkc_plcg1",
    )
)
parts: tuple[Component, ...] = (
    synthesis(receptor, 0 * U/T, source="Optional delivery of full-length TrkC."),
    degradation(receptor, 0.05/T, source="Borrow PDGFRB 20 T free surface lifetime."),
    TrkCResponse(ligand=ligand, receptor=receptor, dimer=dimer, marked=marked,
                 enzyme=free, bound=bound, released=product, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
