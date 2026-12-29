"""SCF-SKP2 competition with KDM2A and FBXL14 in the nucleus.

CPX-3295 roster and Description identify phospho-CDKN1B. Human p27
ubiquitylation work (Nat Cell Biol 2001,
https://www.nature.com/articles/ncb0301_321) requires CKS1. Count
SKP2 with available CKS1 as a competent receptor unit and only the
prephosphorylated client cohort. No cell-cycle transition inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_kdm2a import core, ScfAssembly
from runs.contributions.l09_spop import nuclear_slots, nuclear_donor, Tagging
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


receptor = cell.stock(nucleus, "cks1_competent_skp2", U)
active = cell.stock(nucleus, "active_scf_skp2", U)
client = cell.stock(nucleus, "thr187_phospho_p27", U)
tagged = cell.stock(nucleus, "tagged_p27", U)
occupied = cell.stock(nucleus, "proteasome_p27", U)
products = cell.stock(nucleus, "p27_peptide_equivalents", U)
# Borrow KDM2A exchange and nuclear SPOP transfer/service parameters
# to isolate core competition. Compare at equal nuclear donor supply.
assembly = ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_skp2")
tagging = Tagging(ligase=active, donor=nuclear_donor, client=client, tagged=tagged).named("tag_p27")
parts: tuple[Component, ...] = (
    assembly, tagging, Access(pool=active).named("skp2_access"),
    synthesis(receptor, 0.05 * U / T, source="Assume supply matching KDM2A receptor."),
    degradation(active, 0.1 / T, source="Assume 10 T assembled lifetime as for FBXL14."),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_p27"),
    Process(bound=occupied, free=nuclear_slots, products=products).named("process_p27"),
)
# Finite client pulse. Add active to the shared SCF core balance and
# occupied to the nuclear slot balance. Tagged p27 still counts as intact.
start: dict[Stock, Quantity] = {
    receptor: 0.5 * U, active: 0 * U, client: 0.25 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
