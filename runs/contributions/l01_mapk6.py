"""Connect the PAK3 pulse to HSP27 and monomer release through ERK3.

Compare HSP27 Ser82 transfer and available ACTB across MAPK6 inputs
with matched latent MK5, initially no active MK5. One ATP is debited
at each activation. Count activated MK5 through the existing loss
term and include removed kinase in phosphate balances over time.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pak3 import active as pak3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_mk5 import mk5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Erk3Relay(Component):
    source = (
        "Q16659. PMID 21177870 group I PAK phosphorylation of ERK3 "
        "Ser189 and downstream MK5 activation. PMID 18720373 supports "
        "MK5 binding and cytoplasmic localization. Select PAK3 and "
        "assume rapid association and one effective MK5 activating "
        "phosphate per productive event. Use 1/T unit encounters as "
        "for HSP27, 2/T latent ERK3 access. Buffer protons and Mg."
    )
    upstream: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(latent, capacity=ceiling * latent, grant=proportional)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=priming * upstream * latent * atp,
                  per_cycle=[move(1, latent, active), move(1, atp, adp)], publish_extent=True)
    relay = cycle(rate=activation * active * substrate * atp,
                  per_cycle=[move(1, substrate, downstream), move(1, atp, adp)], publish_extent=True)


latent = cell.stock(cytosol, "available_mapk6", U)
active = cell.stock(cytosol, "mapk6_pser189", U)
target = cell.stock(cytosol, "latent_mk5", U)
route = Erk3Relay(upstream=pak3, latent=latent, active=active, substrate=target,
                  downstream=mk5, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(latent, 0 * U / T, source="Optional MAPK6 pulse without continuing expression."),
    degradation(latent, 0.1 / T, source="R-HSA-5687112. Assume effective 10 T lifetime as for MK5."),
    degradation(active, 0.1 / T, source="Assume phosphorylation leaves lifetime unchanged."),
)
start: dict[Stock, Quantity] = {latent: 0 * U, active: 0 * U, target: 0 * U}
