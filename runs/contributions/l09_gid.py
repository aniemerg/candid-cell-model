"""Can tagged clients draw on otherwise reserved chain-clearance slots?

R03 CPX-876 GO:0061630 and Description (inferred assembly). Human GID4
binding data, PMID 32513738, show context dependence beyond the terminal
residue. Count only an explicitly eligible cohort. Neither peptide affinity
nor the unresolved complex multiplicities specify the cellular tagging rate.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l06_clearance as rqc, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GidTagging(Component):
    source = (
        "CPX-876, RMND5A–RANBP9 variant. Assume receptor-loaded active "
        "complex, available charged ubiquitin donors, no tag reversal. "
        "Low-load rate gives 1 T characteristic delay at 1 U ligase."
    )
    enzyme: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    tag = flow(source=eligible, target=tagged,
               rate=efficiency * enzyme * eligible, publish_total=True)


ligase = cell.stock(cytosol, "gid4_ctl_h_active", U)
eligible = cell.stock(cytosol, "eligible_gid_clients", U)
tagged = cell.stock(cytosol, "tagged_gid_clients", U)
occupied = cell.stock(cytosol, "gid_general_occupied", U)
borrowed = cell.stock(cytosol, "gid_rqc_occupied", U)
products = cell.stock(cytosol, "gid_peptide_equivalents", U)
tagging = GidTagging(enzyme=ligase, eligible=eligible, tagged=tagged)
# Relax strict reservation for this cohort only. Borrow the general
# encounter coefficient on both routes, retaining the much faster native
# RQC capture (8 vs 0.5 per U T). Each slot returns to its original pool.
reserve = Delivery(extracted=tagged, available=rqc.available, occupied=borrowed).named("gid_reserve")
general = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("gid_general")
parts: tuple[Component, ...] = (
    synthesis(ligase, 0.1 * U / T, source="Assume replacement at 1 U active ligase."),
    degradation(ligase, 0.1 / T, source="Assume 10 T lifetime of assembled ligase."),
    tagging, general, reserve, p.Access(pool=tagged).named("gid_access"),
    p.Access(pool=rqc.available).named("rqc_reserve_access"),
    p.Process(bound=occupied, free=p.free, products=products).named("gid_general_release"),
    p.Process(bound=borrowed, free=rqc.available, products=products).named("gid_reserve_release"),
)
# With eligible and stalled-chain pulses, set reserve.encounter to zero
# for exclusive reservation. Count borrowed alongside RQC free and busy.
start: dict[Stock, Quantity] = {
    ligase: 1 * U, eligible: 0 * U, tagged: 0 * U, occupied: 0 * U,
    borrowed: 0 * U, products: 0 * U,
}
