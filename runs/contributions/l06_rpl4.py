"""At fixed Ran and KPNB1 vary RPL4 with IPO7. Compare KPNA1 traffic
and uL2 substrate availability. Disable l06_rpl7.assembly.assemble for
the cohort requiring explicit RPL4. One nuclear RPL4 joins each particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l06_parp16 import target
from runs.contributions.l08_kpna1 import complexed
from runs.contributions.l06_rpl7 import early, partner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Rpl4Import(Component):
    source = (
        "P36578, PMID 11823430 Fig 8 supports importin beta/7 delivery "
        "of rpL4. Resolve that pathway only. Assume 1:1 carriers with "
        "one cargo, 1 T steps at unit partners and one effective Ran-GTP "
        "on beta as in KPNA1. Leave IPO7 nuclear over this pulse. "
        "PMID 32669547 supports incorporation. Assume RPL4 and RPL8 "
        "join the RPL7-bearing particle in one pooled step. Allow two "
        "requests/T for early particle use. No hepatocyte hours mapping."
    )
    beta: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    rpl8: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    rpl21: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=limit * precursor, grant=proportional)
    protein_access = share(rpl21, capacity=limit * rpl21, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    associate = cycle(rate=capture * beta * seven, per_cycle=[move(1, beta, pair), spend(1, seven)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, beta), form(1, seven)])
    load = cycle(rate=capture * pair * cargo, per_cycle=[move(1, pair, loaded), spend(1, cargo)])
    enter = cycle(rate=capture * loaded * ran,
                  per_cycle=[move(1, loaded, nuclear), move(1, ran, returning), form(1, inside)])
    join = cycle(rate=assembly * precursor * nuclear * rpl8,
                 per_cycle=[move(1, precursor, intermediate), spend(1, nuclear), spend(1, rpl8)],
                 publish_extent=True)
    # P46778, human nuclear pre-60S PDB 8FL6 and PMID 32669547.
    # One RPL21 per particle. Assume it occupies the last available
    # site in this cohort at the RPL7 loading scale, not an inferred
    # order. Less RPL21 retains RPL4 and RPL8 before RIOX1 access.
    incorporation = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=incorporation * intermediate * rpl21,
                   per_cycle=[move(1, intermediate, product), spend(1, rpl21)], publish_extent=True)


seven, pair, cargo, loaded = (
    cell.stock(cytosol, name, U) for name in ("free_ipo7", "kpnb1_ipo7", "free_rpl4", "kpnb1_ipo7_rpl4")
)
inside = cell.stock(nucleus, "free_ipo7", U)
nuclear = cell.stock(nucleus, "free_rpl4", U)
rpl21 = cell.stock(nucleus, "free_rpl21", U)
intermediate = cell.stock(nucleus, "rpl4_rpl7_rpl8_pre60s_before_rpl21", U)
route = Rpl4Import(beta=target, seven=seven, pair=pair, cargo=cargo, loaded=loaded, ran=ran_gtp,
                   returning=complexed, inside=inside, nuclear=nuclear, precursor=early,
                   rpl8=partner.protein, intermediate=intermediate, rpl21=rpl21, product=partner.plain)
parts: tuple[Component, ...] = (
    route,
    synthesis(rpl21, 0 * U / T, source="Optional additional nuclear RPL21 supply."),
    degradation(rpl21, 0.1 / T, source="Borrow 10 T free RPL7 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (seven, pair, cargo, loaded, inside, nuclear, intermediate)}
start[rpl21] = 1 * U  # One illustrative allotment for the conditional RPL4 cohort.


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rpl21 = measured_lifetime("RPL21", rpl21)
parts = life_rpl21.renew(parts)
start.update(life_rpl21.start)
