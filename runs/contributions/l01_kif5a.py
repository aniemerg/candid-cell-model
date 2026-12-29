"""Compare chloride passage with both receptor cohorts at equal GABA,
KIF5A and GABARAP. Each traveling carrier retains one motor dimer,
one adaptor and one intact pentamer. Existing generic surface delivery
remains available to cargo that has not recruited the motor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l03_gaba312 as a3, l05_gabaa as a1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReceptorTransit(Component):
    source = (
        "Q12840 PMID 18203753, PMID 23217743 mouse neurons, KIF5A "
        "interacts with GABARAP and supports surface GABA-A delivery. "
        "Assume equal access for these two gamma2-containing pentamers. "
        "Pool post-Golgi loading and use one effective plus-end step per "
        "carrier, absorbing later transit and fusion. One ATP per step. "
        "Borrow dynein 1 T unit turnover at available tracks and equal "
        "unit loading. Assume cargo remains attached during ATP shortage."
    )
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    stepping = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    cargo_access = share(waiting, capacity=ceiling * waiting, grant=proportional)
    recruit = cycle(rate=loading * motor * adaptor * waiting,
                    per_cycle=[move(1, waiting, carrier), spend(1, motor), spend(1, adaptor)])
    deliver = cycle(rate=stepping * carrier * atp,
                    per_cycle=[move(1, carrier, surface), form(1, motor), form(1, adaptor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


class MotorAccess(Component):
    source = "Allow both unit-pool recruitment demands before allocation."
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    motors = share(motor, capacity=ceiling * motor, grant=proportional)
    adaptors = share(adaptor, capacity=ceiling * adaptor, grant=proportional)


motor = cell.stock(cytosol, "active_kif5a_dimers", U)
adaptor = cell.stock(cytosol, "available_gabarap", U)
first = cell.stock(cytosol, "kif5a_gabarap_cpx2167", U)
second = cell.stock(cytosol, "kif5a_gabarap_cpx8721", U)
parts: tuple[Component, ...] = (
    MotorAccess(motor=motor, adaptor=adaptor).named("kif5a_motoraccess"),
    *(ReceptorTransit(motor=motor, adaptor=adaptor, waiting=route.golgi, carrier=carrier,
                      surface=route.closed, atp=atp_c, adp=adp_c, pi=phosphate_c).named(label)
      for route, carrier, label in ((a1, first, "kif5a_2167"), (a3, second, "kif5a_8721"))),
    synthesis(motor, 0 * U / T, source="Optional mature neuronal motor pulse."),
    degradation(motor, 0.05 / T, source="Assume 20 T free motor lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (motor, adaptor, first, second)}
