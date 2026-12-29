"""Q96HZ4. PMID 10851137 and 12972610 support antagonism of
HES1 repression and HES1 destabilization in mammalian neural
contexts. Use an optional nuclear HES6 pulse. Model a 1:1 pair
excluded from the autorepressive homodimer route. Assume intact
HES6 returns on HES1 loss. No direct HES6 promoter occupancy.

At matched Notch input compare HES1 feedback occupancy and RNA
with and without HES6. Count one of each in mixed, two HES1 per
homodimer, including promoter-bound states. Include discarded
HES1 in addition to the original free-chain loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_maml2 import HesContact, chain
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class HesDestabilization(Component):
    source = "Assume twice the free 0.25/T HES1 loss hazard while paired. Proteolysis lumped."
    mixed: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    lost: Stock = reads_amount(U)
    k = parameter(0.5 / T, nonnegative=True)
    remove = cycle(rate=k * mixed, per_cycle=[move(1, mixed, partner), form(1, lost)])


free, mixed, lost = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_hes6", "hes1_hes6", "hes6_degraded_hes1_equivalents",
))
parts: tuple[Component, ...] = (
    HesContact(scaffold=chain, partner=free, assembled=mixed).named("hes1_hes6_pair"),
    RemodelerAccess(pool=mixed).named("hes1_hes6_access"),
    HesDestabilization(mixed=mixed, partner=free, lost=lost),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
