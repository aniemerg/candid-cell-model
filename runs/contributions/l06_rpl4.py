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
    product: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=limit * precursor, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    associate = cycle(rate=capture * beta * seven, per_cycle=[move(1, beta, pair), spend(1, seven)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, beta), form(1, seven)])
    load = cycle(rate=capture * pair * cargo, per_cycle=[move(1, pair, loaded), spend(1, cargo)])
    enter = cycle(rate=capture * loaded * ran,
                  per_cycle=[move(1, loaded, nuclear), move(1, ran, returning), form(1, inside)])
    join = cycle(rate=assembly * precursor * nuclear * rpl8,
                 per_cycle=[move(1, precursor, product), spend(1, nuclear), spend(1, rpl8)],
                 publish_extent=True)


seven, pair, cargo, loaded = (
    cell.stock(cytosol, name, U) for name in ("free_ipo7", "kpnb1_ipo7", "free_rpl4", "kpnb1_ipo7_rpl4")
)
inside = cell.stock(nucleus, "free_ipo7", U)
nuclear = cell.stock(nucleus, "free_rpl4", U)
route = Rpl4Import(beta=target, seven=seven, pair=pair, cargo=cargo, loaded=loaded, ran=ran_gtp,
                   returning=complexed, inside=inside, nuclear=nuclear, precursor=early,
                   rpl8=partner.protein, product=partner.plain)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (seven, pair, cargo, loaded, inside, nuclear)}
