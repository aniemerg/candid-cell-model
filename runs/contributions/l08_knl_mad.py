"""Indirect KNL1 recruitment of the MAD1-bound closed MAD2 fraction.

Q8NG31 and PMID 28604727 support a human BUB1:MAD1 interaction
positioning MAD1:MAD2 near KNL1 repeats. Treat l08_mad1l1.template as
BUB1:BUB3-associated template sites and retain its rapid equilibrium
with unengaged KMN. No direct KNL1:MAD2 reaction. Supply eligible
phosphorylated BUB1:BUB3 as a pulse, separate from MCC BUBR1:BUB3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_mad1l1 import template
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CheckpointPositioning(Component):
    source = (
        "Assume one BUB1 docking equivalent per MAD1-bound MAD2 site "
        "and reversible assembly with a 1 T binding time at unit inputs "
        "and 2 T residence, spanning KMN engagement. Retire occupied "
        "partners together through existing template loss. Treat kinase "
        "activation and phosphorylation as established inputs."
    )
    core: Stock = reads_amount(U)
    bub: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(competent, capacity=ceiling * competent, grant=proportional)
    bind = cycle(rate=capture * core * bub,
                 per_cycle=[move(1, core, competent), spend(1, bub)])
    detach = cycle(rate=release * competent,
                   per_cycle=[move(1, competent, core), form(1, bub)])


core = cell.stock(cytosol, "undocked_mad1_closed_mad2_sites", U)
bub = cell.stock(cytosol, "recruitment_ready_bub1_bub3", U)
route = CheckpointPositioning(core=core, bub=bub, competent=template)
parts: tuple[Component, ...] = (route,)
# Vary bub at equal core and KMN pulses, tracking new MAD2:CDC20
# pairs. Count one core and one BUB1 per competent site until loss.
start: dict[Stock, Quantity] = {core: 0 * U, bub: 0 * U}
