"""Can tagged clients draw on otherwise reserved chain-clearance slots?

R03 CPX-876 GO:0061630 and Description (inferred assembly). Human GID4
binding data, PMID 32513738, show context dependence beyond the terminal
residue. Count only an explicitly eligible cohort. Neither peptide affinity
nor the unresolved complex multiplicities specify the cellular tagging rate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions import l06_clearance as rqc, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_uba1 import enzyme as uba1, loaded
from runs.contributions.l09_per2 import E2Exchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GidTagging(Component):
    source = (
        "CPX-876, PMID 31285494, human MAEA-RMND5A CTLH complex. "
        "P62256 and PMID 29911972 motivate UBE2H pairing. Assume "
        "competent UBE2H and one recruited ligase per eligible client. "
        "Use one Ub at each of four steps as a commitment proxy, "
        "without assigning linkage. Borrow 1 T per unit donor encounter."
    )
    enzyme: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=efficiency * enzyme * eligible * charged,
                per_cycle=[move(1, eligible, tagged), move(1, charged, idle)],
                publish_extent=True)


ligase = cell.stock(cytosol, "gid4_ctl_h_active", U)
eligible = cell.stock(cytosol, "eligible_gid_clients", U)
tagged = cell.stock(cytosol, "tagged_gid_clients", U)
occupied = cell.stock(cytosol, "gid_general_occupied", U)
borrowed = cell.stock(cytosol, "gid_rqc_occupied", U)
products = cell.stock(cytosol, "gid_peptide_equivalents", U)
idle = cell.stock(cytosol, "active_ube2h", U)
charged = cell.stock(cytosol, "ube2h_ub", U)
partial_tags = tuple(cell.stock(cytosol, f"gid_client_ub_{i}", U) for i in range(1, 4))
stages = (eligible, *partial_tags, tagged)
# Assume distributive tagging, with ligase immediately available for reuse.
tagging = tuple(
    GidTagging(enzyme=ligase, eligible=stages[i], tagged=stages[i + 1],
               charged=charged, idle=idle).named(f"gid_add_ub_{i + 1}") for i in range(4)
)
# Relax strict reservation for this cohort only. Borrow the general
# encounter coefficient on both routes, retaining the much faster native
# RQC capture (8 vs 0.5 per U T). Each slot returns to its original pool.
reserve = Delivery(extracted=tagged, available=rqc.available, occupied=borrowed).named("gid_reserve")
general = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("gid_general")
parts: tuple[Component, ...] = (
    # l09_rmnd5a_maea supplies the ligase by joining its two RING subunits.
    degradation(ligase, 0.1 / T, source="Assume 10 T lifetime of assembled ligase."),
    E2Exchange(donor=loaded, acceptor=idle, released=uba1, loaded=charged).named("charge_ube2h"),
    p.Access(pool=idle).named("ube2h_access"),
    p.Access(pool=charged).named("charged_ube2h_access"),
    synthesis(idle, 0.025 * U / T, source="Borrow UBE2R2 active supply."),
    degradation(idle, 0.1 / T, source="Borrow 10 T idle E2 lifetime."),
    *tagging, general, reserve, p.Access(pool=tagged).named("gid_access"),
    p.Access(pool=rqc.available).named("rqc_reserve_access"),
    p.Process(bound=occupied, free=p.free, products=products).named("gid_general_release"),
    p.Process(bound=borrowed, free=rqc.available, products=products).named("gid_reserve_release"),
)
# With eligible and stalled-chain pulses, set reserve.encounter to zero
# for exclusive reservation. Count borrowed alongside RQC free and busy.
start: dict[Stock, Quantity] = {
    idle: 0.25 * U, charged: 0 * U, **{s: 0 * U for s in partial_tags},
    ligase: 1 * U, eligible: 0 * U, tagged: 0 * U, occupied: 0 * U,
    borrowed: 0 * U, products: 0 * U,
}


# UBE2H (UniProt P62256, GO:0004842) supplies the cytosol pool read by E2Exchange.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "UBE2H", idle, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
