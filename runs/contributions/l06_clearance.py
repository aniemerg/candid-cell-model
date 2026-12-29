"""Illustrative processing of the extracted RQC cohort in the cytosol.

Reserve a small synthetic share of proteasome capacity for this cohort.
One occupied slot represents one chain and one service slot, independent
of chain length. Counts track chains, not peptide mass. Fragments leave
this inventory. Other substrates, ATP and ubiquitin recycling are implicit.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend,
)
from runs.contributions.l06_rqc import extracted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChainClearance(Component):
    source = (
        "R03 CPX-2656 Description (ECO:0005547, inferred) links extraction "
        "of the stalled nascent chain to 26S proteasomal degradation. "
        "Assume irreversible capture and first-order service. Both rates "
        "and the number of available slots are illustrative."
    )
    waiting: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    processing: Stock = reads_amount(U)
    binding = parameter(8 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=binding * waiting * available,
        per_cycle=[spend(1, waiting), spend(1, available), form(1, processing)],
        publish_extent=True,
    )
    degrade = flow(
        source=processing, target=available, rate=turnover * processing, publish_total=True,
    )


available = cell.stock(cytosol, "rqc_proteasome_slots", U)
processing = cell.stock(cytosol, "rqc_proteasome_bound_chains", U)
clearance = ChainClearance(waiting=extracted, available=available, processing=processing)
parts: tuple[Component, ...] = (clearance,)
# The tracked cohort begins empty with all reserved slots free.
start: dict[Stock, Quantity] = {available: 0.1 * U, processing: 0 * U}
