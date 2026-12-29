"""A conditional B56 beta branch attenuating active AKT1.

P49760 RHEA:17989 and PMC3060660 Fig 4E support B56 beta binding
to AKT, CLK2-dependent phosphorylation and PP2A core recruitment in
insulin signaling. Extrapolate the liver study to a supplied human
response cohort. Assume a shuttling fraction of AKT1 reaches nuclear
B56 beta. Pool import with capture. Use one representative regulatory
serine on PPP2R5B, leaving additional sites unresolved. Assume both
AKT1 phosphates are released before dissociation and a rapid reset
of B56 beta by buffered phosphatases. Follow inactive AKT1 after return.

With matched B56 beta and doubly phosphorylated AKT1 pulses compare
0.1 and 1 U active CLK2. Observe nuclear A/C availability for B56 alpha
and AKT1 available for ZFP36L1. Count all intermediates in both AKT1
and B56 beta balances. Only holo contains A/C. Assume rapid ATP,
ADP and phosphate exchange and implicit water. No basal insulin input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l09_b56a import core
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class B56BetaRecruitment(Component):
    source = (
        "PMC3060660. Assume 1/T capture, phosphorylation and assembly "
        "at unit partners like AKT1 modification. Assume 1 T holoenzyme "
        "residence, 2 T unprimed residence and 2/T access ceilings."
    )
    kinase: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    akt: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(akt, capacity=ceiling * akt, grant=proportional)
    competition = share(pair, capacity=ceiling * pair, grant=proportional)
    bind = cycle(rate=capture * regulator * akt,
                 per_cycle=[spend(1, regulator), spend(1, akt), form(1, pair)])
    unbind = cycle(rate=release * pair,
                   per_cycle=[spend(1, pair), form(1, regulator), form(1, akt)])
    mark = cycle(rate=activity * kinase * atp * pair,
                 per_cycle=[move(1, atp, adp), move(1, pair, primed)], publish_extent=True)
    recruit = cycle(rate=assembly * core * primed,
                    per_cycle=[spend(1, core), spend(1, primed), form(1, holo)])
    attenuate = cycle(
        rate=reset * holo,
        per_cycle=[spend(1, holo), form(1, core), form(1, regulator), form(1, inactive), form(3, pi)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_clk2", U)
b56 = cell.stock(nucleus, "available_ppp2r5b", U)
pair = cell.stock(nucleus, "b56b_akt1_2p", U)
primed = cell.stock(nucleus, "phospho_b56b_akt1_2p", U)
holo = cell.stock(nucleus, "pp2a_b56b_akt1_2p", U)
inactive = cell.stock(cytosol, "dephosphorylated_akt1", U)
route = B56BetaRecruitment(kinase=active, regulator=b56, akt=akt, pair=pair, primed=primed,
                           core=core, holo=holo, inactive=inactive, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    # l05_b56b_klhl15 returns nuclear B56 beta to the cytosol, a second
    # draw beside capture by AKT1. Same synthetic 2/T ceiling.
    Access(pool=b56).named("nuclear_ppp2r5b_access"),
    synthesis(active, 0 * U / T, source="Only a supplied active CLK2 pulse in this comparison."),
    degradation(active, 0.1 / T, source="Borrow AKT1 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 0 * U, b56: 0 * U, pair: 0 * U, primed: 0 * U, holo: 0 * U, inactive: 0 * U,
}
