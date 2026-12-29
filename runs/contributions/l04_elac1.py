"""Add ELAC1 to the existing damaged tyrosine tRNA pulse.

R03 Q9H777 GO:0004549 IDA 687620, cytosolic IDA 687631–2.
Vertebrate recycling work (PMID 32075755) identifies ELAC1 as the
enzyme removing cyclic phosphate after ANKZF1 cleavage and distinguishes
this from ELAC2-mediated trailer removal in primary tRNA maturation.
Use the existing optional CCA-deficient substrate. Tyrosine identity
is an illustrative restriction and no generic stall implies this cargo.

Assume ELAC1 and ANGEL2 have access to the same damaged ends, with
equal effective activities for comparison. The 2/T shared ceiling is
their combined unit-pool rate. Water is buffered. End cleaning releases
phosphate and uses no nucleotide. The sole l05_angel2 TRNT1 reaction
charges two CTP and one ATP per completed repair and returns tRNA to
YARS1. No further CCA restoration is counted.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_angel2 as repair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ElacEndCleaning(Component):
    source = "PMID 32075755. Compete for exposed cyclic ends with the existing ANGEL2 reaction."
    enzyme: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    hydroxyl: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cyclic, capacity=ceiling * cyclic, grant=proportional)
    clean = cycle(
        rate=activity * enzyme * cyclic,
        per_cycle=[spend(1, cyclic), form(1, hydroxyl), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_elac1", U)
reaction = ElacEndCleaning(
    enzyme=active, cyclic=repair.cyclic, hydroxyl=repair.hydroxyl, pi=repair.phosphate_c,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume steady cytosolic supply as for ANGEL2."),
    degradation(active, 0.1 / T, source="Borrow the illustrative ANGEL2 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
