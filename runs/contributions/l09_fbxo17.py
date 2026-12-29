"""Competition across compartments for uncommitted SCF components.

R03 CPX-7927 Description (inferred). Lung epithelial experiments including
mouse MLE cells (PMC5418045) support proteasome-dependent loss of GSK3B.
Borrow the direction only for an eligible soluble human cohort. No claims
about tissue-specific rates or phosphorylation of downstream targets.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_kdm2a import ScfAssembly, core as nuclear_core
from runs.contributions.l09_spop import CoreExchange, Tagging
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


core = cell.stock(cytosol, "competent_scf_core", U)
receptor = cell.stock(cytosol, "free_fbxo17", U)
active = cell.stock(cytosol, "active_scf_fbxo17", U)
client = cell.stock(cytosol, "eligible_gsk3b", U)
tagged = cell.stock(cytosol, "tagged_gsk3b", U)
occupied = cell.stock(cytosol, "proteasome_gsk3b", U)
products = cell.stock(cytosol, "gsk3b_peptide_equivalents", U)
# Reuse the 1 T CUL3 exchange timescale for a single SCF set. Its
# subunits may move separately. Supply remains with l09_kdm2a.
exchange = CoreExchange(cyt=core, nuc=nuclear_core).named("scf_exchange")
assembly = ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_fbxo17")
tagging = Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_gsk3b")
parts: tuple[Component, ...] = (
    exchange, assembly, tagging,
    Access(pool=core).named("cytosolic_scf_access"), Access(pool=active).named("fbxo17_access"),
    # l05_gskip docks eligible kinase, a second draw beside tagging.
    Access(pool=client).named("eligible_gsk3b_access"),
    synthesis(receptor, 0.05 * U / T, source="Assume supply matching SKP2."),
    degradation(active, 0.1 / T, source="Borrow 10 T assembled lifetime from FBXL14."),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_gsk3b"),
    Process(bound=occupied, free=free, products=products).named("process_gsk3b"),
)
# Illustrative pulse with matching free core pools. Count occupied
# GSK3B in both capacity and substrate balances until processing.
start: dict[Stock, Quantity] = {
    core: 0.5 * U, receptor: 0.5 * U, active: 0 * U, client: 0.25 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
