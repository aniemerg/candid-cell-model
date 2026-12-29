"""PMID 38096226 Fig 3, Shh-dependent Stk36 loop phosphorylation
(T158/S159 study numbering) with ULK4 dispensable for activation.
Compare ULK4 capture and GLI3 nuclear entry across SMO occupancy.
Replace direct active preload with competent unmarked STK36.
Count two phosphates per activated kinase through tip complexes
until existing active loss. Each GLI substrate charge is separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_gpr161 import smo, occupied
from runs.contributions.l12_stk36 import active
from runs.nuclear_inventory import cell


class FuActivation(Component):
    source = (
        "Borrow trans-autophosphorylation from fly Fu as a working "
        "hypothesis. One competent neighboring kinase retained per "
        "activation. Lump two transfers into one effective event with "
        "SMO half-response 1 U and 1/T saturated signal at unit kinase "
        "and ATP. No additional ULK4 requirement or reverse reaction."
    )
    plain: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    _signal = free + occupied
    _neighbors = plain + active
    activate = cycle(rate=activity * plain * _neighbors * donor * donor * _signal / (1 * U + _signal),
                     per_cycle=[move(1, plain, active), move(2, donor, spent)], publish_extent=True)


plain = cell.stock(cilium, "unmarked_stk36", U)
parts: tuple[Component, ...] = (
    FuActivation(plain=plain, active=active, free=smo, occupied=occupied, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {plain: 0 * U}
