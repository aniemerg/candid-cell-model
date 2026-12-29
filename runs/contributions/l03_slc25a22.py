"""Q9H936 RHEA:70955. Reconstituted human GC1, PMID 11897791,
glutamate Km 4.85 mM and Vmax 63.1 micromol/min/g. Use the same
1 mM per cytosolic U and rapid outer membrane access as GC2.
Track net inward symport in a hepatocyte-like pulse. Omit exchange
and reverse transport. Debit one proton equivalent, no extra charge.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_slc25a18 import inside, outside, gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GC1Entry(Component):
    source = (
        "Borrow GC2 drive half response and adjust the assumed 2/T "
        "maximum by the assay ratio 63.1/15.7. This comparison assumes "
        "equal active carrier mass per U and equal reconstitution yield."
    )
    carrier: Stock = reads_amount(U)
    source_glu: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    half = parameter(4.85 * U, nonnegative=True)
    turnover = parameter((2 * 63.1 / 15.7) / T, nonnegative=True)
    transport = cycle(
        rate=turnover * carrier * drive / (8 * U + drive) * source_glu / (half + source_glu),
        per_cycle=[move(1, source_glu, destination), spend(1, drive)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a22", U)
route = GC1Entry(carrier=active, source_glu=outside, destination=inside, drive=gradient)
# PMID 29449567 Data 2 row 4402 primary nondividing human hepatocytes,
# SLC25A22 half-lives 121.859 and 166.971 h. Assume gene-level turnover
# applies to active GC1 and local 10 min/T, k = ln(2)/(144.415 * 6) per T.
loss_rate = 0.0008 / T
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.0008 * U / T, source="Balance unit inserted GC1 supply."),
    degradation(active, loss_rate, source="Hepatocyte mean half-life proxy as above."),
)
# Vary glutamate at equal active GC1 and GC2. Sum uptake extents
# for glutamate delivered to GOT2 and proton equivalents consumed.
start: dict[Stock, Quantity] = {active: 1 * U}
