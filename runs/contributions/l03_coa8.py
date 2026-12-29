"""Q96IL0 PMID 30552096. Human cell evidence supports protection
of complex IV assembly by matrix-facing COA8. Restrict the effect
to the CO1/CO2 intermediate awaiting CO3 as a sensitivity case.
The target intermediate, contact and degradation machinery are
unresolved. No assertion of direct peroxide scavenging or catalysis.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_txnrd2 import peroxide
from runs.contributions.l03_timm23_sort import second
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AssemblyRetention(Component):
    source = (
        "Use matrix peroxide as an index of oxidative burden. "
        "Assume at most 0.2/T commitment to loss as for orphan "
        "CO3 and independent unit midpoints for burden and "
        "protection. Stop before proteolysis and metal recovery."
    )
    available: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    burden: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    risk = parameter(0.2 / T, nonnegative=True)
    loss = flow(source=available, target=retired,
                rate=risk * available * burden / (1 * U + burden) * (1 * U / (1 * U + factor)),
                publish_total=True)


factor = cell.stock(matrix, "matrix_face_coa8", U)
retired = cell.stock(matrix, "retired_co1_co2_iv_intermediate", U)
parts: tuple[Component, ...] = (
    AssemblyRetention(available=second, factor=factor, burden=peroxide, retired=retired),
    Access(pool=second).named("coa8_s3_access"),
    synthesis(factor, 0.05 * U / T, source="Unit mature supply balance under permissive import."),
    degradation(factor, 0.05 / T, source="Borrow HIGD2A loss for mature COA8 only."),
)
# At fixed SOD2 input compare GPX1 turnover and COA8 availability.
# Retired plus available plus completions counts arrivals to this
# stage. Each retirement retains CO1, CO2 and both CuA coppers and
# reduces the cohort reaching PET100.
start: dict[Stock, Quantity] = {factor: 1 * U, retired: 0 * U}
