"""Nucleolar RPS9 competes for a finite NPM1 chaperone pool.

P46781 PMID 34516797 human processome, PMC2414277 RPS9:B23
interaction. Count one effective NPM1 binding unit per RPS9 without
specifying oligomer size. Assume protection while associated and
release before incorporation. Vary NPM1 at matched RPS9, compare
new eS17 uptake and the NMD3 route's free chaperone availability.
Track both free and bound NPM1 and count retained RPS9 by load extent.

Replace equal ordinary processome capacity with optional sets below.
Resolve RPS9 before RPS17 within a common assembly window. The order
of these two captures is an assumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l05_rps17 as early
from runs.contributions.l05_nmd3 import npm1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rps9Protection(Component):
    source = "Assume a reversible 1 T encounter and hold at 1 U NPM1."
    free: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * free * chaperone, per_cycle=[move(1, free, held), spend(1, chaperone)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, free), form(1, chaperone)])


free, held, sets, waiting = (cell.stock(nucleus, name, U) for name in (
    "free_rps9", "npm1_rps9", "ssu_sets_requiring_rps9_rps17", "ssu_waiting_rps9",
))
parts: tuple[Component, ...] = (
    Rps9Protection(free=free, chaperone=npm1, held=held),
    early.body.EarlyBodyAssembly(sets=sets, precursor=early.body.next_step.pre_rrna, waiting=waiting,
                                 free=free, loaded=early.waiting).named("rps9_assembly"),
    Access(pool=npm1).named("shuttling_npm1_access"),
    Access(pool=free).named("rps9_access"),
    synthesis(free, 0 * U / T, source="Optional nucleolar arrival."),
    degradation(free, 0.1 / T, source="Match orphan eS17 lifetime without mapping hepatocyte hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, sets, waiting)}


# RPS9 (UniProt P46781, GO:0003735) supplies the nucleus pool read by EarlyBodyAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_rps9 = measured_lifetime("RPS9", free)
parts = life_rps9.renew(parts)
start.update(life_rps9.start)
expression_birth = expression_sources.replace_supply(
    parts, "RPS9", life_rps9.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
