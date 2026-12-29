"""A short pulse of Naked2 at the cytosolic face of post-Golgi vesicles.

R03 Q96BH1 IPI 600768 (Q969F2). PMC2527346 reports Naked2 turnover
(60 min half-life in the cellular assay), RNF25-directed ubiquitination
and protection by TGF-alpha binding. Borrow direction and select the
available fraction only. No minute-to-T conversion or receptor signaling.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Escort(Component):
    source = (
        "PMC2527346, polarized epithelial cargo. Assume one tail per "
        "Naked2 and full protection until release at the basolateral "
        "surface. Match the synthetic tagging hazard at unit inputs and "
        "assume 1 T mean transit with immediate escort reuse."
    )
    escort: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    load = cycle(
        rate=binding * escort * cargo,
        per_cycle=[spend(1, escort), spend(1, cargo), form(1, bound)],
    )
    deliver = cycle(
        rate=transit * bound,
        per_cycle=[spend(1, bound), form(1, escort), form(1, arrived)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_rnf25", U)
client = cell.stock(cytosol, "available_nkd2", U)
cargo = cell.stock(cytosol, "post_golgi_tgfa", U)
bound = cell.stock(cytosol, "nkd2_tgfa", U)
arrived = cell.stock(cytosol, "basolateral_tgfa_arrivals", U)
tagged = cell.stock(cytosol, "tagged_nkd2", U)
occupied = cell.stock(cytosol, "proteasome_nkd2", U)
products = cell.stock(cytosol, "nkd2_peptide_equivalents", U)
escort = Escort(escort=client, cargo=cargo, bound=bound, arrived=arrived)
tagging = Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_nkd2")
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_nkd2")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_nkd2")
parts: tuple[Component, ...] = (
    escort, tagging, delivery, processing, p.Access(pool=client).named("nkd2_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced ligase delivery at 1 U."),
    degradation(active, 0.1 / T, source="Borrow MGRN1 10 T ligase lifetime."),
)
# Add a Naked2 pulse with or without a synthetic unit of cargo.
start: dict[Stock, Quantity] = {
    active: 1 * U, client: 0 * U, cargo: 1 * U, bound: 0 * U, arrived: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
