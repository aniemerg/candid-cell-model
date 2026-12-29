"""Q8TES7. Yang et al. doi:10.1038/s41467-018-04469-1 observed
reduced Smoothened enrichment in FBF1-deficient mammalian cilia.
Choose impaired retention as one explanation. Count docked sites as
FBF1-positive matrices, including those from already competent sites.
Use immature sites alone to isolate the FBF1 input in l12_c2cd3.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l11_cep83 import docked
from runs.contributions.l12_gpr161 import smo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixRetention(Component):
    source = (
        "Assume free activated SMO escapes laterally to a periciliary "
        "membrane pool on the 1 T trafficking scale. Each 1 U matrix "
        "adds one T to mean residence. Bound SMO must first release "
        "PKA. Ignore reentry during this pulse."
    )
    matrix: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    escape = parameter(1 / T, nonnegative=True)
    retention = parameter(1 / U, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    leave = flow(source=free, target=outside, rate=escape * free / (1 + retention * matrix),
                 publish_total=True)


outside = cell.stock(cytosol, "periciliary_membrane_smoothened", U)
parts: tuple[Component, ...] = (MatrixRetention(matrix=docked, free=smo, outside=outside),)
# At matched SMO pulse follow free PKA and GPR161 capture. Count SMO
# in free, PKA-bound and escaped forms, without consuming matrix.
start: dict[Stock, Quantity] = {outside: 0 * U}
