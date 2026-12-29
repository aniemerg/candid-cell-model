"""Optional phosphotyrosine tracer, with product release preceding free Pi.

No endogenous protein target assigned. Count substrate + dephosphorylated
product for the tracer, and substrate + phosphoenzyme + cumulative hydrolysis
for its phosphate. Only the hydrolyzed fraction becomes available to GAPDH.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrlTurnover(Component):
    source = (
        "Q93096 row 594584 EXP. PMC2118714 Table 1 phosphotyrosine "
        "peptide assays motivate a generic accessible pTyr cohort. "
        "PMC12192612 PTP4A1 phosphocysteine structure and slow turnover "
        "support a separate covalent intermediate. Assume a 1 T initial "
        "transfer at unit inputs and 20 T hydrolysis to expose the lag. "
        "Buffered water, active reduced enzyme, protection while modified."
    )
    free: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.05 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    remove = cycle(
        rate=transfer * free * substrate,
        per_cycle=[move(1, substrate, product), move(1, free, intermediate)],
    )
    regenerate = cycle(
        rate=hydrolysis * intermediate,
        per_cycle=[move(1, intermediate, free), form(1, phosphate)], publish_extent=True,
    )


free = cell.stock(cytosol, "active_ptp4a1", U)
bound = cell.stock(cytosol, "ptp4a1_phosphocysteine", U)
substrate = cell.stock(cytosol, "ptp4a1_phosphotyrosine_tracer", U)
product = cell.stock(cytosol, "ptp4a1_tyrosine_tracer", U)
reaction = PrlTurnover(
    free=free, intermediate=bound, substrate=substrate, product=product, phosphate=phosphate_c,
)
supply = synthesis(free, 0.02 * U / T, source="Assume net maturation balances free loss at 1 U.")
loss = degradation(free, 0.02 / T, source="Assume 50 T lifetime exceeds phosphoenzyme residence.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {free: 1 * U, bound: 0 * U, substrate: 0 * U, product: 0 * U}
