"""eS6 loading onto an early small subunit before RPS23 accounting.

P62753 PMID 23636399, PMC7549620 overview of early processing dependence
on body proteins including eS6. Assume one nucleolar RPS6 recruited to
each selected precursor. The ordering relative to RPS23 is illustrative.
Both routes converge on the existing RPS23 waiting state. No new count of
mature RPS6, which remains implicit within each 40S through marking.

Replace equal ordinary processome capacity with the optional sets below.
Vary free RPS6 with matched pre-rRNA, follow RPS23 uptake and mature
40S availability for S6K2. Count loading extents as chain incorporation,
and waiting particles in RNA and processome balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, reads_amount, spend
from runs import expression_sources
from runs.contributions import l05_rps23 as next_step
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EarlyBodyAssembly(Component):
    source = "Match the 2/(U T) capture and 4/(U T) loading scales of RPS23."
    sets: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = cycle(rate=next_step.reaction.association * sets * precursor,
                    per_cycle=[move(1, sets, waiting), spend(1, precursor)])
    load = cycle(rate=next_step.reaction.loading * waiting * free,
                 per_cycle=[move(1, waiting, loaded), spend(1, free)], publish_extent=True)


sets = cell.stock(nucleus, "ssu_sets_requiring_rps6_rps23", U)
waiting = cell.stock(nucleus, "ssu_waiting_rps6", U)
free = cell.stock(nucleus, "free_nucleolar_rps6", U)
parts: tuple[Component, ...] = (
    EarlyBodyAssembly(sets=sets, precursor=next_step.pre_rrna, waiting=waiting,
                      free=free, loaded=next_step.waiting),
    Access(pool=free).named("rps6_access"),
    synthesis(free, 0 * U / T, source="Optional synthesis including rapid nuclear import."),
    degradation(free, 0.1 / T, source="Assume 10 T orphan lifetime. No transfer of hepatocyte hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sets, waiting, free)}


# RPS6 (UniProt P62753, GO:0003735) supplies the nucleus pool read by EarlyBodyAssembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_rps6 = measured_lifetime("RPS6", free)
parts = life_rps6.renew(parts)
start.update(life_rps6.start)
expression_birth = expression_sources.replace_supply(
    parts, "RPS6", life_rps6.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
