"""Recover ER GluA1 chains for pairing with CPEB3-controlled GluA2.

Replace part of the free GluA1 input by an acylated pulse. Follow
assembly and subsequent RAB39B export with fixed GluA2 supply.
Count one GluA1 per dimer, two per tetramer, and one released palmitate
per converted chain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l06_cpeb3 import a1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GluaOneRecovery(Component):
    source = (
        "Q8TCG5 RHEA:19233 PMID 30135643 ER CPT1C-dependent GluA1 "
        "surface delivery. Treat one palmitoylation site as limiting "
        "and assume its hydrolysis precedes productive pairing for "
        "this subset. The exact order relative to assembly is uncertain. "
        "Borrow ABHD17A dilute cleavage of 1/T at unit enzyme. "
        "Buffer water and protons. No carnitine transfer."
    )
    enzyme: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    recover = cycle(rate=cleavage * enzyme * acylated,
                    per_cycle=[move(1, acylated, available), form(1, lipid)], publish_extent=True)


active = cell.stock(cytosol, "er_active_cpt1c", U)
acylated = cell.stock(cytosol, "er_palmitoylated_glua1_chain", U)
parts: tuple[Component, ...] = (
    GluaOneRecovery(enzyme=active, acylated=acylated, available=a1, lipid=palmitate),
    synthesis(active, 0 * U / T, source="Conditional neuronal ER pulse."),
    degradation(active, 0.1 / T, source="Borrow ABHD17A mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, acylated: 0 * U}
