"""LRPPRC:SLIRP protects the existing delivery cohort in the matrix.

Reactome R-HSA-9837034 binding is owned by l12_lrpprc. PMID 22661577
(HeLa cells) supports suppression of PNPase/SUV3-mediated decay.
Extend the original short-pulse approximation to allow loss while free.
One U tracks a whole message equivalent even after fragmentation.
Free + loaded + degraded is constant for this closed cohort. Less
loaded carrier reduces the initiation term already read by MRPS10.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l12_lrpprc import message
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixDecay(Component):
    source = (
        "PMID 22661577. Assume complete protection during occupancy. "
        "At 1 U active matrix complex allow a 20 T mean free lifetime, "
        "slow against 1/T delivery at unit SSU. Assume excess phosphate "
        "and helicase fuel, with RNA length and processivity absorbed "
        "in clearance. Cap combined loading and removal at twice the "
        "unit-carrier loading hazard."
    )
    enzyme: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    clearance = parameter(0.05 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(exposed, capacity=ceiling * exposed, grant=proportional)
    digest = flow(source=exposed, target=fragments, rate=clearance * enzyme * exposed,
                  publish_total=True)


enzyme = cell.stock(matrix, "active_pnpt1_supv3l1", U)
fragments = cell.stock(matrix, "degraded_matrix_template_equivalents", U)
decay = MatrixDecay(enzyme=enzyme, exposed=message, fragments=fragments)
parts: tuple[Component, ...] = (
    decay,
    synthesis(enzyme, 0.05 * U / T, source="Assume assembly and matrix delivery balance unit stock."),
    degradation(enzyme, 0.05 / T, source="Borrow 20 T matrix lifetime from TRMT61B."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, fragments: 0 * U}
