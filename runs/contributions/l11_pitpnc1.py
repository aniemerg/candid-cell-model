"""At fixed ER PI compare surface kinase and lipin flux as PLD2 varies.

Count both occupied states in the carrier balance and each one in the
corresponding lipid total. Delivery can occur in either arm independently.
No obligatory one-for-one exchange or additional ATP hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pitpna import er_pi
from runs.contributions.l05_bdkrb2 import pa
from runs.contributions.l10_ctdnep1 import pa as er_pa
from runs.contributions.l11_scp2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PIAndPA(Component):
    source = (
        "Q9UKF7 PMID 22822086 human PITPNC1 transfers PI and PA and "
        "binds PLD-derived PA. Assume compatible chains in the surface "
        "pulse, one pocket and net transfer toward dilute acceptors "
        "maintained by SCP2-associated PI kinase and ER lipin. Borrow "
        "PITPNA 1 T capture at unit donor and 1 T release for both "
        "cargoes, with two pools/T free carrier access including loss."
    )
    free: Stock = reads_amount(U)
    bound_pi: Stock = reads_amount(U)
    bound_pa: Stock = reads_amount(U)
    er_pi: Stock = reads_amount(U)
    er_pa: Stock = reads_amount(U)
    pm_pi: Stock = reads_amount(U)
    pm_pa: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load_pi = cycle(rate=capture * free * er_pi, per_cycle=[move(1, er_pi, bound_pi), spend(1, free)])
    load_pa = cycle(rate=capture * free * pm_pa, per_cycle=[move(1, pm_pa, bound_pa), spend(1, free)])
    unload_pi = cycle(rate=release * bound_pi, per_cycle=[move(1, bound_pi, pm_pi), form(1, free)],
                      publish_extent=True)
    unload_pa = cycle(rate=release * bound_pa, per_cycle=[move(1, bound_pa, er_pa), form(1, free)],
                      publish_extent=True)


free = cell.stock(cytosol, "free_pitpnc1", U)
bound_pi = cell.stock(cytosol, "pitpnc1_pi", U)
bound_pa = cell.stock(cytosol, "pitpnc1_pa", U)
route = PIAndPA(free=free, bound_pi=bound_pi, bound_pa=bound_pa, er_pi=er_pi, er_pa=er_pa, pm_pi=surface, pm_pa=pa)
supply = synthesis(free, 0 * U / T, source="Optional free shuttle pulse.")
loss = degradation(free, 0.1 / T, source="Assume 10 T free carrier lifetime and stable occupied states.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {free: 0 * U, bound_pi: 0 * U, bound_pa: 0 * U}
