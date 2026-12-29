"""Treat a pulse of 12S particles separately from existing assembly inputs.

Reactome R-HSA-6793057 (human mt-12S C841). UniProt Q96CB9 and
PMIDs 21531335, 23022348 distinguish the MTERF4-independent SSU role
from LSU maturation. Allocate a dedicated matrix NSUN4 fraction from
the implicit excess in l06_mterf4. It cannot also enter those dimers.
The optional marked cohort proceeds to METTL17, an assumed ordering.
Other particles retain their previous paths because the requirement
for this particular mark in every assembly is unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mettl17 import immature
from runs.contributions.l03_mettl8 import sah, sam
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmallSubunitMark(Component):
    source = (
        "R-HSA-6793057, one SAM to SAH per 5-methylcytidine. Borrow "
        "TRMT61B saturation turnover (1/T) and assumed 1 U donor and "
        "particle half-saturation amounts. METTL17 occupancy follows "
        "the transfer with intervening processing treated as fast."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    methylate = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor) * unmarked / (1 * U + unmarked),
        per_cycle=[spend(1, unmarked), spend(1, donor), form(1, marked), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "nsun4_for_small_subunit", U)
unmarked = cell.stock(matrix, "pre_ssu_unmodified_c841", U)
mark = SmallSubunitMark(enzyme=active, donor=sam, product=sah, unmarked=unmarked, marked=immature)
parts: tuple[Component, ...] = (
    mark,
    synthesis(active, 0.05 * U / T, source="Assume delivery balances unit SSU-directed pool."),
    degradation(active, 0.05 / T, source="Borrow 20 T TRMT61B lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, unmarked: 0 * U}
