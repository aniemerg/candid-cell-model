"""Resolve the implicit ATG2 carrier in the ERdj8 growth window.

Q96BY7 RHEA:38895. PMID 31721365 supports human ATG2B-mediated
tethering and lipid transfer enhanced by WIPI4 and anionic membranes.
Assign the existing PE tracer to ATG2B. ATG2A's PC and PS transfers
remain distinct. Compare PE for PIGG versus LC3 at fixed unsealed
cargo, ERdj8 and ER donor. Every transfer still debits the same ER
inventory once. No obligatory ATP or counterlipid.
"""

from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow, spend
from runs.contributions.l01_erdj8 import growth
from runs.contributions.l09_atg2a import patch
from runs.contributions.l09_pi3p import pi3p
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BridgeRecruitment(Component):
    source = (
        "Assume one WIPI4 per recruited ATG2B and fast PI3P sampling "
        "with negligible depletion. Borrow ATG2A 0.5 U half recruitment, "
        "unit encounter and 2 T residence. Assume WIPI4 doubles transfer "
        "and PS further enhances recruited transfer by up to 50%. "
        "At 1 U free ATG2B alone retain the original growth law."
    )
    bridge: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    ps: Stock = reads_amount(U)
    delivery: Flow = reads_flow(U / T)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * bridge * adaptor * signal / (0.5 * U + signal),
                    per_cycle=[spend(1, bridge), spend(1, adaptor), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, bridge), form(1, adaptor)])
    _effective = bridge + bound * (2 * U + 3 * ps) / (1 * U + ps)
    transport = control(target=delivery, replace=delivery.baseline * _effective / (1 * U))


active = cell.stock(cytosol, "contact_competent_atg2b", U)
wipi4 = cell.stock(cytosol, "available_wipi4", U)
bound = cell.stock(cytosol, "patch_atg2b_wipi4", U)
route = BridgeRecruitment(bridge=active, adaptor=wipi4, bound=bound,
                          signal=pi3p, ps=patch, delivery=growth.expand).named("atg2b_bridgerecruitment")
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("atg2b_access"),
    synthesis(active, 0.1 * U / T, source="Match ATG2A idle supply."),
    degradation(active, 0.1 / T, source="Borrow 10 T free ATG2A lifetime."),
)
# Closed WIPI4 cohort. Add bound to both ATG2B and WIPI4 totals.
start: dict[Stock, Quantity] = {active: 1 * U, wipi4: 1 * U, bound: 0 * U}
