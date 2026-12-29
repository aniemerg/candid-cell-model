"""Test accessible ER b5 reduction as an optional CYB5R4 route.

Compare cumulative SCD1 and SC5D transfer at equal initial ferrous b5.
Two one-electron acceptors recover for each oxidized NADH. Exclude
soluble and outer mitochondrial b5 and the separate SCD5 proxy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_sc5d import reduced, oxidized
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class B5Recharging(Component):
    source = (
        "Q7L1T6 RHEA:46680 PMID 10611283. PMC2943328 shows isolated "
        "Ncb5or reductase domain can reduce Cyb5A. Transfer to external "
        "ER b5 by intact enzyme is a hypothesis. Retain intrinsic b5 "
        "and FAD with enzyme, assume cytosolic NADH access, rapid "
        "second transfer and buffered protons. Match SCD1 demand at "
        "2 U ferric b5 and unit enzyme and NADH, one event/T."
    )
    enzyme: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(0.5 / (U * U * T), nonnegative=True)
    recharge = cycle(rate=turnover * enzyme * ferric * donor,
                     per_cycle=[move(2, ferric, ferrous), move(1, donor, spent)], publish_extent=True)


active = cell.stock(cytosol, "er_accessible_cyb5r4", U)
route = B5Recharging(enzyme=active, ferric=oxidized, ferrous=reduced, donor=nadh, spent=nad)
supply = synthesis(active, 0 * U / T, source="Optional membrane-accessible pool only.")
loss = degradation(active, 0.02 / T, source="Borrow SCD1 illustrative 50 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
