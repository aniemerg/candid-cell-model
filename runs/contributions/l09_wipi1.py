"""Q5MNZ9. PMID 31271352 human ATG2A transfer between liposomes
enhanced by WIPI1 at PI3P-bearing membranes. Model a functional
tether unit, not a stable soluble heterodimer. Reassign carrier
from basal exchange. Both routes conserve ER plus phagophore PS.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_atg2a import active, pi3p, er_ps, patch
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tether(Component):
    source = (
        "Borrow ATG2B-WIPI4 1/(U T) encounter, 0.5/T dissociation "
        "and negligible PI3P occupancy with 0.5 U recruitment midpoint. "
        "Assume one WIPI1 per bridge, twofold basal maximal transfer "
        "as in ATG2B and equal tracer capacities in both directions."
    )
    bridge: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    recruit = cycle(rate=association * bridge * adaptor * signal / (0.5 * U + signal),
                    per_cycle=[move(1, bridge, bound), spend(1, adaptor)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, bridge), form(1, adaptor)])
    donate = flow(source=er, target=patch, rate=transfer * bound * er, publish_total=True)
    recover = flow(source=patch, target=er, rate=transfer * bound * patch, publish_total=True)


wipi1 = cell.stock(cytosol, "available_wipi1", U)
bound = cell.stock(cytosol, "patch_atg2a_wipi1", U)
parts: tuple[Component, ...] = (
    Tether(bridge=active, adaptor=wipi1, signal=pi3p, bound=bound,
           er=er_ps, patch=patch).named("wipi1_tether"),
    Access(pool=active).named("atg2a_access"),
    Access(pool=wipi1).named("wipi1_access"),
    Access(pool=patch).named("phagophore_ps_exchange_access"),
    synthesis(wipi1, 0.1 * U / T, source="Assume supply equal to ATG2A."),
    degradation(wipi1, 0.1 / T, source="Borrow free ATG2A lifetime."),
)
start: dict[Stock, Quantity] = {wipi1: 1 * U, bound: 0 * U}
