"""Cytosolic polyol flux competes with glucose efflux and TXNRD1.

P15121 GO:0004032 (IEA), 177596 (IDA). Partially purified human
erythrocyte enzyme, PMID 3933003: activated form showed apparent
glucose Km 0.68 mM, native preparation biphasic. Model only an
activated cohort. Borrow 0.68 U as the half-point assuming 1 mM/U
for glucose in this comparison. No calibration of GLUT4 or NADPH.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AldoseReduction(Component):
    source = (
        "Assume initial net reduction with buffered protons and no sorbitol "
        "clearance. Low NADPH limit with 1/T consumption at 1 U enzyme and "
        "saturating glucose. Assume permissive glucose access up to 4 U/T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(4 * U / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling, grant=proportional)
    half = parameter(0.68 * U, within=(0.001, 1000))
    efficiency = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(
        rate=efficiency * enzyme * donor * substrate / (half + substrate),
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_akr1b1", U)
sorbitol = cell.stock(cytosol, "sorbitol", U)
reaction = AldoseReduction(enzyme=enzyme, substrate=glucose, product=sorbitol, donor=nadph, spent=nadp)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume balanced active supply at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Assumed 10 T active lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, sorbitol: 0 * U}
