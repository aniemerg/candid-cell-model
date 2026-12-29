"""P16234 GO:0004714 IDA 183087 specifies receptor as input.
PMC361148, stimulated alpha receptor kinase insert experiments:
phosphorylation-dependent PI3K association. Count two docking-site
modifications serially, pooling their order. Requiring both for stable
recruitment is a limiting approximation. No inferred proliferative response.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorPulse(Component):
    source = (
        "Fixed ligand-activated dimer cohort, one tracked tail per dimer. "
        "Partner kinase remains active in both writing states. Use 1 T "
        "per available site at unit ATP, with two choices initially. "
        "Assume stable marks before appreciable loss or internalization."
    )
    unmarked: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=2 * activity * unmarked * atp,
                  per_cycle=[move(1, unmarked, single), move(1, atp, adp)])
    second = cycle(rate=activity * single * atp,
                   per_cycle=[move(1, single, double), move(1, atp, adp)])


class EffectorBinding(Component):
    source = (
        "Assume one preformed class IA PI3K equivalent per doubly marked "
        "tail, recruitment in 1 T at unit supply and 2 T mean residence. "
        "Read occupancy only, distinct from class III lipid kinase."
    )
    site: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * site * free,
                 per_cycle=[spend(1, site), spend(1, free), form(1, bound)])
    release = cycle(rate=escape * bound,
                    per_cycle=[spend(1, bound), form(1, site), form(1, free)])


unmarked, single, double, bound = (
    cell.stock(cytosol, "pdgfra_" + state, U) for state in ("active", "one_p", "two_p", "two_p_pi3k")
)
free = cell.stock(cytosol, "available_class_ia_pi3k", U)
pulse = ReceptorPulse(unmarked=unmarked, single=single, double=double, atp=atp_c, adp=adp_c)
binding = EffectorBinding(site=double, free=free, bound=bound)
parts: tuple[Component, ...] = (pulse, binding)
# Optional activated pulse. Tail phosphate = single + 2 * (double + bound).
start: dict[Stock, Quantity] = {unmarked: 0 * U, single: 0 * U, double: 0 * U, bound: 0 * U, free: 1 * U}
