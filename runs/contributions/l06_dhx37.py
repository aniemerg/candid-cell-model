"""Resolve an optional U3-bound post-A1 cohort. Compare available
processome recovery after capture at fixed ATP. Count occupied particles
in both coding-region balances and in DHX37 and reusable factor totals.
Other post-A1 routes remain lumped for particles outside this cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_processome as ss
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import synthesis, degradation


class U3Release(Component):
    source = (
        "Q8IY37 PMID 30582406 human DHX37-dependent U3 release, PMID "
        "34516797 SSU structures. Assume one effective "
        "ATP per productive remodeling and rapid nuclear exchange. Return "
        "U3 within one available set. Follow l05_processome bookkeeping "
        "for remaining coding regions without assigning LSU cleavage to "
        "DHX37. Assume 1 T capture at unit enzyme, 1/T remodeling at unit "
        "ATP with UTP14A and 2/T free enzyme access."
    )
    # PMID 30582406, direct human UTP14A interaction and ATPase
    # stimulation. Assume recruitment after capture, retaining basal
    # remodeling at half the stimulated rate. Ratio and order are
    # illustrative. Primed particles withhold both factors.
    adaptor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    sets: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(adaptor, capacity=limit * adaptor, grant=proportional)
    routes = share(occupied, capacity=limit * occupied, grant=proportional)
    access = share(free, capacity=limit * free, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=capture * free * substrate,
                   per_cycle=[spend(1, free), move(1, substrate, occupied)])
    basal = parameter(0.5 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * occupied * adaptor,
                    per_cycle=[move(1, occupied, primed), spend(1, adaptor)])
    stimulated = cycle(rate=activity * primed * atp,
                       per_cycle=[move(1, primed, free), form(1, adaptor), move(1, atp, adp),
                                  form(1, pi), form(1, sets), form(1, small), form(1, large)],
                       publish_extent=True)
    release = cycle(rate=basal * occupied * atp,
                    per_cycle=[move(1, occupied, free), move(1, atp, adp), form(1, pi),
                               form(1, sets), form(1, small), form(1, large)], publish_extent=True)


active = cell.stock(nucleus, "active_dhx37", U)
bound = cell.stock(nucleus, "dhx37_post_a1_u3", U)
utp14a = cell.stock(nucleus, "available_utp14a", U)
primed = cell.stock(nucleus, "utp14a_dhx37_post_a1_u3", U)
# DHX37 (UniProt Q8IY37, RHEA:13065) supplies the nucleus pool read by U3Release.
# Fold the cytosolic chain before nuclear entry. Assume one available site per mature chain,
# with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_dhx37 = measured_lifetime("DHX37", active)
expression_birth = expression_sources.supply(
    "DHX37", life_dhx37.arrival, life_dhx37.input(0 * U / T, 0.1 / T),
    source='Optional DHX37 pulse as basal release is lumped.',
    route="nuclear_folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    U3Release(adaptor=utp14a, primed=primed, free=active, substrate=ss.post, occupied=bound, sets=ss.available, small=ss.immature,
              large=ss.remainder, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(utp14a, 0.025 * U / T, source="Balance processome-scale nuclear supply at 0.25 U."),
    degradation(utp14a, 0.1 / T, source="Borrow DHX37 loss. Hepatocyte hours lack T mapping."),
    *expression_birth.parts,
    life_dhx37.retire(0.1 / T, source="Assume 10 T free residence and protected bound enzyme."),
)
start: dict[Stock, Quantity] = {utp14a: 0.25 * U, primed: 0 * U, active: 0 * U, bound: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *life_dhx37.acquisition)
start.update(life_dhx37.start)
