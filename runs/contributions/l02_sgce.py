"""R-HSA-9913330. PMID 10993904 supports gamma association with
the smooth muscle epsilon/beta/delta complex and sarcospan. Select
this combination rather than requiring zeta as a fifth subunit.
Use the beta-delta-gamma intermediate from l02_sgc. Supply epsilon
only for a compatible expression context.

Assume gamma precedes epsilon and use the alpha route's 1/(U T)
completion and 2/T intermediate access. At fixed beta and delta,
alpha and epsilon compete if coexpressed. Both assembled quartets
enter the same Golgi SSPN reaction. Count one of each common chain
per quartet. Export totals preserve origin up to the Golgi boundary.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_sgc import trio
from runs.contributions.l02_sspn import quartet
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpsilonSarcoglycan(Component):
    source = __doc__
    scaffold: Stock = reads_amount(U)
    epsilon: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=limit * scaffold, grant=proportional)
    join = cycle(rate=capture * scaffold * epsilon,
                 per_cycle=[move(1, scaffold, assembled), spend(1, epsilon)], publish_extent=True)


epsilon, assembled, loaded, outbound = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "er_sgce", "er_sgc_bdge", "copii_sgc_bdge", "outbound_sgc_bdge",
    )
)
parts: tuple[Component, ...] = (
    EpsilonSarcoglycan(scaffold=trio, epsilon=epsilon, assembled=assembled),
    Budding(cargo=assembled, capacity=free, loaded=loaded, outbound=outbound,
            arrived=quartet).named("epsilon_sarcoglycan_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
