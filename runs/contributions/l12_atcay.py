"""Q86WG3. PMID 19861499 reports KLC binding and movement of
caytaxin along neurites in cultured neurons. Use light-chain-bearing
tetramers for the shared kinesin-1 cohort. Resolve caytaxin itself
as cargo without assigning its puncta a specific organelle identity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuriteTransport(Component):
    source = (
        "One effective caytaxin cargo per motor. Borrow nesprin encounter "
        "and release rates. Allow abortive release before distal arrival. "
        "Use l12_kif5c track dependence and one ATP budget per trip. "
        "Return the intact motor to availability on arrival with return "
        "time unresolved. No increase in intrinsic motor activity."
    )
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * motor * cargo,
                 per_cycle=[move(1, cargo, bound), spend(1, motor)])
    unload = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, cargo), form(1, motor)])
    arrive = cycle(rate=travel * bound * atp * track / (1 * U + track),
                   per_cycle=[move(1, bound, distal), form(1, motor),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


cargo = cell.stock(cytosol, "proximal_caytaxin", U)
bound = cell.stock(cytosol, "klc_kinesin_caytaxin", U)
distal = cell.stock(cytosol, "neurite_distal_caytaxin", U)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("caytaxin_transit_access"),
    # Motor loading here and KGA capture in l12b_gls_atcay both draw on it.
    Access(pool=cargo).named("proximal_caytaxin_access"),
    NeuriteTransport(motor=mobile, cargo=cargo, bound=bound, track=polymer,
                     distal=distal, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Compare GluA2 delivery at equal motor input. Count bound with motors
# and in conserved proximal + bound + distal caytaxin.
start: dict[Stock, Quantity] = {cargo: 0 * U, bound: 0 * U, distal: 0 * U}
