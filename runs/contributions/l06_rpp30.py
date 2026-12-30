"""Vary RPP30 at fixed incomplete P cores and P3 dimer supply.
Count one RPP30 in half-loaded sets and two through P3, RPP40 and
active RNase P. Follow competition for RPP40 and tRNA leader removal.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_pop7 import first
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class Rpp30Assembly(Component):
    source = (
        "P78346 CPX-2877 and PMID 30454648 support two copies on human "
        "RNase P. Assume matched cores already include POP5 and RPP14. "
        "Resolve two equivalent independent positions with 1/T capture "
        "per empty position at 1 U RPP30, 4/T shared access. Pool "
        "subsequent P3 and RPP40 loading in existing components. This "
        "ordering is illustrative. CPX-2876 multiplicities are unresolved, "
        "so do not transfer the two-copy rule to MRP."
    )
    free: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    first_copy = cycle(rate=2 * binding * core * free,
                       per_cycle=[move(1, core, single), spend(1, free)])
    second_copy = cycle(rate=binding * single * free,
                        per_cycle=[move(1, single, complete), spend(1, free)], publish_extent=True)


free = cell.stock(nucleus, "free_rpp30", U)
core = cell.stock(nucleus, "rnase_p_before_rpp30_p3_rpp40", U)
single = cell.stock(nucleus, "rnase_p_one_rpp30", U)
assembly = Rpp30Assembly(free=free, core=core, single=single, complete=first)
# RPP30 (UniProt P78346, GO:0004526) supplies the nucleus pool read by Rpp30Assembly.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "RPP30", free, 0 * U / T,
    source='Optional free RPP30 pulse.',
    route="nuclear", existing_message=True,
)
loss = degradation(free, 0.1 / T, source="Borrow free RPP40 lifetime of 10 T.")
parts: tuple[Component, ...] = (assembly, *expression_birth.parts, loss)
start: dict[Stock, Quantity] = {free: 0 * U, core: 0 * U, single: 0 * U}
start.update(expression_birth.start)
