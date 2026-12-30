"""R-HSA-9948427 cytosolic post-tagging RQC branch.

Start with an optional separate 60S cohort carrying LTN1, NEMF, TCF25
and K48-tagged peptidyl-tRNA-Ala. Reserve the matching 40S as l06_rqc
does. Never charge an ordinary l06_rqc stall for a second extraction.
PMID 31011209 resolves the terminal CCA loss and cyclic phosphate in
cell-free RQC. Carry the old CCA into the discarded chain equivalents,
restore the tRNA with fresh CTP and ATP, and return it to AARS1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_angel2 as repair, l06_rqc as rqc
from runs.contributions.l06_aars1 import free as trna_ala
from runs.contributions.l09_vcp import motor, hexamer
from runs.contributions.l09_ufd1 import pair
from runs.contributions.l06_clearance import available as proteasome
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.translation import free as ribosomes
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation, synthesis


class RqcCleavage(Component):
    source = (
        "Assume recruitment of one VCP:UFD1:NPLOC4 per RQC set, with "
        "the l06_rqc binding scale. Cleavage licenses extraction, then "
        "return the ribosome set before the RQC factors. "
        "Assume 1/T cleavage at unit ANKZF1 and l09_vcp effective ATP "
        "cost and unit turnover. Ignore idle motor ATP use."
    )
    cargo: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    unloaded: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    processing: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(3 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    extraction = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * cargo * motor,
                    per_cycle=[spend(1, cargo), spend(1, motor), form(1, docked)])
    cut = cycle(rate=activity * docked * nuclease,
                per_cycle=[move(1, docked, cleaved), form(1, cyclic)], publish_extent=True)
    release = cycle(
        rate=extraction * cleaved * atp,
        per_cycle=[spend(1, cleaved), move(1, atp, adp), form(1, pi), form(1, adaptor),
                   form(1, ribosome), form(1, escort)],
        publish_extent=True,
    )
    # R-HSA-9949632, yeast inference. VCP and RQC stay on the extracted
    # peptide after UFD1:NPLOC4 release. Escort accompanies
    # client into the same finite proteasome pool as l06_clearance.
    # Borrow its 8/(U T) capture. Avoid a second capture of this client.
    products: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    capture = parameter(8 / (U * T), nonnegative=True)
    handoff = cycle(
        rate=capture * escort * available,
        per_cycle=[spend(1, escort), move(1, available, processing)],
        publish_extent=True,
    )
    # R-HSA-9949676. Resolve this branch separately inside the shared
    # reserve so only cargo bearing the modeled three Ub yields a trimer.
    # Assume escort remains until completion. Pool proteasomal chain
    # release and peptide breakdown at the l06_clearance 1/T service rate.
    turnover = parameter(1 / T, nonnegative=True)
    degrade = cycle(
        rate=turnover * processing,
        per_cycle=[move(1, processing, available), form(1, slot), form(1, unloaded),
                   form(1, products), form(1, chain)],
        publish_extent=True,
    )


class FreeChainRecovery(Component):
    source = (
        "PMID 7578059, isopeptidase T removes proximal Ub sequentially "
        "from unanchored K48 chains. Assume buffered water and l09_mindy2 "
        "unit encounter rates for each cut, without fitted chain preferences."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=activity * enzyme * tri,
                 per_cycle=[move(1, tri, di), form(1, monomer)])
    split = cycle(rate=activity * enzyme * di,
                  per_cycle=[spend(1, di), form(2, monomer)], publish_extent=True)


class AlaEndRepair(repair.TyrEndRepair):
    source = "Borrow ANGEL2 and TRNT1 chemistry and rates from Tyr for the Ala end."


active = cell.stock(cytosol, "active_ankzf1", U)
cargo = cell.stock(cytosol, "rqc_k48_peptidyl_trna_ala", U)
docked = cell.stock(cytosol, "vcp_rqc_k48_peptidyl_trna_ala", U)
cleaved = cell.stock(cytosol, "vcp_rqc_k48_peptidyl_cca", U)
cyclic = cell.stock(cytosol, "trna_ala_cyclic_no_cca", U)
hydroxyl = cell.stock(cytosol, "trna_ala_hydroxyl_no_cca", U)
escort = cell.stock(cytosol, "vcp_rqc_escorted_chain", U)
processing = cell.stock(cytosol, "proteasome_vcp_rqc_escorted_chain", U)
products = cell.stock(cytosol, "rqc_peptide_cca_equivalents", U)
tri = cell.stock(cytosol, "free_k48_triubiquitin", U)
di = cell.stock(cytosol, "free_k48_diubiquitin", U)
usp5 = cell.stock(cytosol, "active_usp5", U)
recovery = FreeChainRecovery(enzyme=usp5, tri=tri, di=di, monomer=ubiquitin)
route = RqcCleavage(
    products=products, chain=tri,
    cargo=cargo, motor=motor, docked=docked, nuclease=active, cleaved=cleaved,
    cyclic=cyclic, slot=rqc.available, ribosome=ribosomes, adaptor=pair,
    unloaded=hexamer, escort=escort, available=proteasome, processing=processing,
    atp=atp_c, adp=adp_c, pi=repair.phosphate_c,
)
restore = AlaEndRepair(
    angel2=repair.angel2, trnt1=repair.trnt1, cyclic=cyclic, hydroxyl=hydroxyl,
    pi=repair.phosphate_c, ctp=repair.ctp, atp=atp_c, ppi=repair.ppi, repaired=trna_ala,
)
# ANKZF1 (UniProt Q9H8Y5, GO:0004521) supplies the cytosol pool read by RqcCleavage.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ANKZF1", active, 0.1 * U / T,
    source='Assume supply matching ANGEL2.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, restore, recovery,
    synthesis(usp5, 0.1 * U / T, source="Assume balanced supply at unit USP5."),
    degradation(usp5, 0.1 / T, source="Borrow MINDY2 synthetic lifetime."),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Assume ANGEL2-like 10 T mean lifetime."),
)
# Count cargo, docked and cleaved in both RQC and ribosome totals.
# Docked and cleaved withhold intact motors. Escort holds VCP and
# an RQC slot without the ribosome or UFD1:NPLOC4. Processing also
# holds one proteasome. Each completed chain returns 3 Ub equivalents.
start: dict[Stock, Quantity] = {
    processing: 0 * U, products: 0 * U, tri: 0 * U, di: 0 * U, usp5: 1 * U,
    active: 1 * U, cargo: 0 * U, docked: 0 * U, cleaved: 0 * U,
    cyclic: 0 * U, hydroxyl: 0 * U, escort: 0 * U,
}
start.update(expression_birth.start)
