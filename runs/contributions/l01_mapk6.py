"""Connect the PAK3 pulse to HSP27 and monomer release through ERK3.

Compare HSP27 Ser82 transfer and available ACTB across MAPK6 inputs
with matched latent MK5, initially no active MK5. One ATP is debited
at each activation. Count activated MK5 through the existing loss
term and include removed kinase in phosphate balances over time.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pak3 import active as pak3
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_ireb2 import pair, cdc14a
from runs.contributions.l10_nak import phosphate_c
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
    stable_active: Stock = reads_amount(U)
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
    relay = cycle(rate=activation * (active + stable_active) * substrate * atp,
                  per_cycle=[move(1, substrate, downstream), move(1, atp, adp)], publish_extent=True)


class MitoticErk3(Component):
    source = (
        "PMID 20236090, purified cyclin B-CDK1 tail phosphorylation "
        "and mitotic ERK3 stabilization. Lump four sites into one state "
        "with four ATP and 4 T completion at unit inputs. Select CDC14A "
        "for matched reversal. Assume doubled lifetime without changing "
        "PAK3 activation or MK5 catalysis. Compare MK5 output at fixed "
        "PAK3 across CDK1 pulses. Each stabilized molecule retains four "
        "extra phosphates until reset or retirement."
    )
    kinase: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    activated_access = share(primed, capacity=ceiling * primed, grant=proportional)
    stable_access = share(stable, capacity=ceiling * stable, grant=proportional)
    dual_access = share(both, capacity=ceiling * both, grant=proportional)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / (U * T), nonnegative=True)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    protect = cycle(rate=transfer * kinase * plain * atp,
                    per_cycle=[move(1, plain, stable), move(4, atp, adp)])
    protect_active = cycle(rate=transfer * kinase * primed * atp,
                           per_cycle=[move(1, primed, both), move(4, atp, adp)])
    reset = cycle(rate=recovery * eraser * stable, per_cycle=[move(1, stable, plain), form(4, pi)])
    reset_active = cycle(rate=recovery * eraser * both, per_cycle=[move(1, both, primed), form(4, pi)])
    prime = cycle(rate=priming * upstream * stable * atp,
                  per_cycle=[move(1, stable, both), move(1, atp, adp)], publish_extent=True)


latent = cell.stock(cytosol, "available_mapk6", U)
active = cell.stock(cytosol, "mapk6_pser189", U)
target = cell.stock(cytosol, "latent_mk5", U)
stable = cell.stock(cytosol, "cdk1_stabilized_mapk6", U)
both = cell.stock(cytosol, "cdk1_stabilized_mapk6_pser189", U)
route = Erk3Relay(upstream=pak3, latent=latent, active=active, substrate=target,
                  downstream=mk5, atp=atp_c, adp=adp_c, stable_active=both)
parts: tuple[Component, ...] = (
    route,
    # N-terminal tagging in l09_mapk6_nterm draws on the latent kinase
    # beside the relay, the mitotic route and the loss below.
    Access(pool=latent).named("available_mapk6_access"),
    MitoticErk3(kinase=pair, eraser=cdc14a, upstream=pak3, plain=latent, primed=active,
                stable=stable, both=both, atp=atp_c, adp=adp_c, pi=phosphate_c),
    degradation(stable, 0.05 / T, source="Assumed twofold mitotic stabilization."),
    degradation(both, 0.05 / T, source="Same protection with Ser189 marked."),
    synthesis(latent, 0 * U / T, source="Optional MAPK6 pulse without continuing expression."),
    degradation(latent, 0.1 / T, source="R-HSA-5687112. Assume effective 10 T lifetime as for MK5."),
    degradation(active, 0.1 / T, source="Assume phosphorylation leaves lifetime unchanged."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (latent, active, target, stable, both)}
