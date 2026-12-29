"""At fixed EMC2, WNK1, EMC8 and membrane sets, vary EMC9 message
and follow EMC2-EMC8 pairing and shared tail-anchor delivery.
Each busy unit reserves an 80S. Count one EMC9 per free chain, EMC2
pair and descendant insertase including client occupancy and idle loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l06_emc_assembly import nine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EmcNineSupply(tr.Translation):
    source = (
        "Q9Y3B6 PMID 32439656 and 32459176 human alternative EMC8 "
        "or EMC9 subunit. Treat free EMC9 as soluble and folded upon "
        "completion using shared translation defaults. No SEC61 or "
        "independent insertion. Keep l06_emc_assembly allocation and "
        "its extrapolation of WNK1 handoff to EMC9, with no assumption "
        "that a bulk insertase measurement fixes the EMC9 fraction."
    )


message = cell.stock(cytosol, "emc9_mrna", U)
inactive = cell.stock(cytosol, "inactive_emc9_mrna", U)
busy = cell.stock(cytosol, "emc9_ribosomes", U)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("emc9_decay"),
    EmcNineSupply(message=message, free=tr.free, engaged=busy, product=nine),
    degradation(nine, 0.2 / T, source="Borrow the 5 T exposed EMC2 lifetime for unpaired EMC9."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, busy)}
