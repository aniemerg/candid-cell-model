"""R-HSA-9940477 and R-HSA-9940460, PMID 29795351.

Permit CBX3 in place of CBX1 on ADNP–CHD4. Assume a single alternative
HP1 unit and omit mixed complexes. Borrow the same assembly and repeat
occupancy rates as the CBX1 route. The two trimers compete with CTCF
for one shared footprint. No H3K9 methylation is required for recruitment.

At equal ADNP, available H3K9me2 can draw CBX3 away from assembly,
leaving more of the ADNP–CHD4 pair for CBX1. Free, me2-bound, assembled
and repeat-bound CBX3 sum to the supplied pulse. No second supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l04_cbx3 import reader
from runs.contributions.l07_chahp import AdnpContact, pair, site
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class GammaAccess(Component):
    source = "Assume 3/T ceiling, the sum of unit-input me2 and ChAHP capture hazards."
    free: Stock = reads_amount(U)
    rate = parameter(3 / T, nonnegative=True)
    partition = share(free, capacity=rate * free, grant=proportional)


trimer = cell.stock(nucleus, "adnp_chd4_cbx3", U)
occupied = cell.stock(nucleus, "sine_chahp_gamma", U)
parts: tuple[Component, ...] = (
    # Use the CBX3 owner’s common 2/T budget for all captures.
    AdnpContact(reader=pair, free=reader, bound=trimer).named("chahp_gamma_assembly"),
    RemodelerAccess(pool=trimer).named("chahp_gamma_access"),
    AdnpContact(reader=trimer, free=site, bound=occupied).named("sine_chahp_gamma"),
)
start: dict[Stock, Quantity] = {trimer: 0 * U, occupied: 0 * U}
