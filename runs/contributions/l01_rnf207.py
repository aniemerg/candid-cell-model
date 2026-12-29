"""RNF207-dependent maturation of an ER KCNH2 cohort.

Q6ZRF8, PMID 25281747 reports association with core-glycosylated HERG
and about 30% higher membrane abundance in HEK293 cells. Test assisted
maturation as one explanation. Do not fit that difference to a rate
or change conductance. Supply immature tetramer equivalents and compare
COPII use and closed surface abundance at fixed input across RNF207.
Delivery enters the closed stock outside the l07_kcnh2 tail interval.
Every cargo state carries four chains. Include immature and surface
loss, bound RNF207 and loaded coat in their respective balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l07_kcnh2 import closed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChannelAssistance(Component):
    source = (
        "Assume one RNF207 per client, with implicit folding machinery. "
        "Borrow 1 T unit capture and assisted folding from CFTR. Assume "
        "equal unassisted maturation and loss at 0.25/T, 2 T escape "
        "and protection while associated. No direct ubiquitin transfer."
    )
    immature: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.25 / T, nonnegative=True)
    assisted = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * immature * helper,
                 per_cycle=[move(1, immature, bound), spend(1, helper)])
    abort = cycle(rate=release * bound, per_cycle=[move(1, bound, immature), form(1, helper)])
    mature = flow(source=immature, target=ready, rate=basal * immature)
    finish = cycle(rate=assisted * bound, per_cycle=[move(1, bound, ready), form(1, helper)])


helper = cell.stock(cytosol, "er_available_rnf207", U)
immature, bound, ready, loaded, outbound, golgi = cohort = tuple(
    cell.stock(cytosol, "kcnh2_" + name, U) for name in
    ("er_immature", "rnf207", "er_ready", "copii", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    ChannelAssistance(immature=immature, helper=helper, bound=bound, ready=ready),
    *(Access(pool=s).named("kcnh2_access_" + s.key.replace(".", "_")) for s in (helper, immature, bound)),
    synthesis(helper, 0 * U / T, source="Optional finite RNF207 pulse."),
    degradation(helper, 0.05 / T, source="Borrow free DNAJA1 residence."),
    degradation(immature, 0.25 / T, source="Assume 4 T lifetime before maturation."),
    coat.Budding(cargo=ready, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("kcnh2_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("kcnh2_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (helper, *cohort)}
