"""P07864 137156-9 and 137172 (IEA), PMID 35646544 for human LDHC.

Restrict to the cytosolic L-lactate reaction, with a separate C4
tetramer pulse. Both LDH forms see identical substrate and redox pools.
Use l06_ldh4 and l10_mct1 access policies. Explicitly preserve the same
apparent equilibrium at pH 7: changing isozyme availability can change
flux, but cannot change the equilibrium of the same chemical reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import lactate, nad, nadh
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LdhCExchange(Component):
    source = (
        "RHEA:23444. Borrow l06_ldh4 1.11e-4 oxidation ratio from "
        "PMC3343042 and 0.5/T reduction at unit enzyme and NADH for "
        "parity only. Unsaturated, no proton dynamics."
    )
    enzyme: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    lac: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * pyr * reduced,
                   per_cycle=[move(1, pyr, lac), move(1, reduced, oxidized)], publish_extent=True)
    oxidize = cycle(rate=0.000111 * activity * enzyme * lac * oxidized,
                    per_cycle=[move(1, lac, pyr), move(1, oxidized, reduced)], publish_extent=True)


active = cell.stock(cytosol, "active_ldh_c4", U)
exchange = LdhCExchange(enzyme=active, pyr=pyruvate, lac=lactate, oxidized=nad, reduced=nadh)
supply = synthesis(active, 0 * U / T, source="Supplemental C4 assembly off in the reference cohort.")
loss = degradation(active, 0.05 / T, source="Match the assumed 20 T LDH4 lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
