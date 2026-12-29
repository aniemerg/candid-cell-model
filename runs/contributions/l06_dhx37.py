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
from runs.protein_turnover import synthesis, degradation


class U3Release(Component):
    source = (
        "Q8IY37 PMID 30582406 human DHX37-dependent U3 release, PMID "
        "34516797 SSU structures. Assume permissive UTP14A, one effective "
        "ATP per productive remodeling and rapid nuclear exchange. Return "
        "U3 within one available set. Follow l05_processome bookkeeping "
        "for remaining coding regions without assigning LSU cleavage to "
        "DHX37. Assume 1 T capture at unit enzyme, 1/T remodeling at unit "
        "ATP and 2/T free enzyme access."
    )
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
    access = share(free, capacity=limit * free, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=capture * free * substrate,
                   per_cycle=[spend(1, free), move(1, substrate, occupied)])
    release = cycle(rate=activity * occupied * atp,
                    per_cycle=[move(1, occupied, free), move(1, atp, adp), form(1, pi),
                               form(1, sets), form(1, small), form(1, large)], publish_extent=True)


active = cell.stock(nucleus, "active_dhx37", U)
bound = cell.stock(nucleus, "dhx37_post_a1_u3", U)
parts: tuple[Component, ...] = (
    U3Release(free=active, substrate=ss.post, occupied=bound, sets=ss.available, small=ss.immature,
              large=ss.remainder, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional DHX37 pulse as basal release is lumped."),
    degradation(active, 0.1 / T, source="Assume 10 T free residence and protected bound enzyme."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
