"""Q96PZ0 rows 626710 and 626723. Human PUS7 experiments on
intact cytoplasmic tRNA-Gln (PMC8599909 Fig 5) support U13 as
a substrate and the need for intact tRNA architecture. Use nuclear
enzyme before export. No nucleotide consumed by isomerization.

Supply an additional folded tRNA pulse. Compete productive binding
with immediate export at equal rates at 1 U enzyme. Assume 1 T
residence before release and a further 1 T for export. Both forms
enter the same QARS1 pool with equal competence. Any delay comes
from occupancy, without asserting a modification checkpoint.
Only free PUS7 retires. Total modified export counts new Psi13 sites."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, share, proportional
from runs.contributions.l05_snat1 import trna


class Pus7Processing(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    trna: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    choice = share(folded, capacity=ceiling * folded, grant=proportional)
    bind = cycle(rate=binding * active * folded,
                 per_cycle=[spend(1, folded), spend(1, active), form(1, bound)])
    isomerize = cycle(rate=turnover * bound,
                      per_cycle=[spend(1, bound), form(1, active), form(1, modified)])
    bypass = flow(source=folded, target=trna, rate=transit * folded, publish_total=True)
    export = flow(source=modified, target=trna, rate=transit * modified, publish_total=True)


active = cell.stock(nucleus, "free_pus7", U)
folded = cell.stock(nucleus, "gln_trna_u13", U)
bound = cell.stock(nucleus, "pus7_bound_trna_gln", U)
modified = cell.stock(nucleus, "gln_trna_psi13", U)
reaction = Pus7Processing(
    active=active,
    folded=folded,
    bound=bound,
    modified=modified,
    trna=trna,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    folded: 0 * U,
    bound: 0 * U,
    modified: 0 * U,
}


# PUS7 (UniProt Q96PZ0, RHEA:54572) supplies the nucleus pool read by Pus7Processing.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PUS7", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
