"""Muscle sarcoglycan assembly precedes delivery to Golgi SSPN.

R-HSA-9913338 places tetramer transfer between the ER and Golgi
membranes. PMID 14981741 (heterologous expression) and PMID 26709803
support a beta-delta core. Use gamma before alpha as one assembly
path, one each per quartet. Assume folded membrane-inserted subunits,
stable during the pulse. Use one shared COPII cargo slot per intact
quartet as a transport approximation. Specific adaptor unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_sspn import quartet
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SarcoglycanAssembly(Component):
    source = (
        "Assume 1 T assembly times at unit subunit inputs, like the "
        "laminin-211 secretory cohort. Omit dissociation and partial exit."
    )
    beta: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    trio: Stock = reads_amount(U)
    completed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=association * beta * delta,
                 per_cycle=[move(1, beta, core), spend(1, delta)])
    extend = cycle(rate=association * core * gamma,
                   per_cycle=[move(1, core, trio), spend(1, gamma)])
    close = cycle(rate=association * trio * alpha,
                  per_cycle=[move(1, trio, completed), spend(1, alpha)])


alpha, beta, gamma, delta = (cell.stock(cytosol, "er_sgc" + subunit, U) for subunit in "abgd")
core = cell.stock(cytosol, "er_sgcb_sgcd", U)
trio = cell.stock(cytosol, "er_sgcb_sgcd_sgcg", U)
completed = cell.stock(cytosol, "er_sarcoglycan_quartet", U)
loaded = cell.stock(cytosol, "copii_sarcoglycan_quartet", U)
outbound = cell.stock(cytosol, "outbound_sarcoglycan_quartet", U)
assembly = SarcoglycanAssembly(beta=beta, delta=delta, gamma=gamma, alpha=alpha,
                              core=core, trio=trio, completed=completed)
export = Budding(cargo=completed, capacity=free, loaded=loaded, outbound=outbound,
                 arrived=quartet).named("sarcoglycan_delivery")
parts: tuple[Component, ...] = (assembly, export)
# Replace a Golgi quartet pulse with four equal ER inputs. Compare SSPN
# occupancy at full vs limited delta. Loaded counts one occupied coat unit.
# All stages from completed to laminin-bound DAG1 retain four subunits.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha, beta, gamma, delta, core, trio, completed, loaded, outbound)
}
