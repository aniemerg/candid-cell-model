"""Q9Y267 RHEA:35015. PMID 33882315 supports inner membrane uptake in
sperm, with mouse physiology evidence. Represent a preassembled mature
sperm cohort only when seeded. No new synthesis over this short pulse.
Treat outer membrane access as fast. No counterion assigned. Compare
cytosolic RFK flux at fixed RFVT input. Each matrix molecule removes
one cytosolic riboflavin, so less is available to make FMN for IYD.
Matrix flavin conversion beyond uptake remains unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l08_riboflavin import inside
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class FlavinEntry(Component):
    source = (
        "PMID 33882315. Assume 1 U half occupancy and 1/T turnover "
        "for comparison with RFK at unit ATP. Allow 3/T combined access."
    )
    transporter: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    partition = share(precursor, capacity=limit * precursor, grant=proportional)
    uptake = flow(source=precursor, target=imported,
                  rate=turnover * transporter * precursor / (1 * U + precursor),
                  publish_total=True)


carrier = cell.stock(matrix, "inner_membrane_slc22a14", U)
riboflavin = cell.stock(matrix, "riboflavin", U)
parts: tuple[Component, ...] = (
    FlavinEntry(transporter=carrier, precursor=inside, imported=riboflavin),
    degradation(carrier, 0.1 / T, source="Borrow RFVT2 synthetic 10 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, riboflavin: 0 * U}
