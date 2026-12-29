"""Q6PI78, PMID 40691517. Resolve Na-dependent calcium export
through mitochondrial TMEM65 separately from SLC8B1 H/Ca exchange.
Borrow the 3 Na per Ca electrogenic case from the mammalian
energy budget doi:10.1152/ajpcell.90010.2026. Coupling ratio
for isolated TMEM65 is uncertain. Limit to polarized forward
efflux with rapid IMS sodium equilibration and initially low matrix Na.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_uniporter import matrix_calcium, calcium, gradient
from runs.contributions.l03_slc41a3 import sodium, sodium_in
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixSodiumCalciumExchange(Component):
    source = (
        "Use 3 U half response for cytosolic Na with cubic "
        "dependence, 1 U half response for drive. Match SLC8B1 "
        "nominal outward hazard 0.25/T at 1 U carrier, 3 U Na "
        "and 1 U drive. Charge one inward positive equivalent."
    )
    carrier: Stock = reads_amount(U)
    matrix_ca: Stock = reads_amount(U)
    cytosolic_ca: Stock = reads_amount(U)
    matrix_na: Stock = reads_amount(U)
    cytosolic_na: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _na3 = cytosolic_na * cytosolic_na * cytosolic_na
    efflux = cycle(
        rate=activity * carrier * matrix_ca * _na3 / (27 * U * U * U + _na3) * drive / (1 * U + drive),
        per_cycle=[move(1, matrix_ca, cytosolic_ca), move(3, cytosolic_na, matrix_na), spend(1, drive)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_tmem65", U)
parts: tuple[Component, ...] = (
    MatrixSodiumCalciumExchange(carrier=active, matrix_ca=matrix_calcium, cytosolic_ca=calcium,
                                matrix_na=sodium, cytosolic_na=sodium_in, drive=gradient),
    synthesis(active, 0.1 * U / T, source="Assume balanced insertion at unit carrier as for SLC8B1."),
    degradation(active, 0.1 / T, source="Borrow SLC8B1 lifetime of 10 T."),
)
# Compare matrix calcium available to PDP1 at equal MCU supply.
# Each outward Ca adds three Na to the same pool as SLC41A3.
start: dict[Stock, Quantity] = {active: 1 * U}
