"""Supply mS33 to the same assembly reaction as uS10m.

R03 Q9Y291 rows 768750-51 (small subunit membership, NAS).
The human cryo-EM model https://www.rcsb.org/structure/3J9M resolves
one mS33 (BC) and one uS10m (JB) per ribosome. Use that 1:1 ratio in
l03_mrps10. The assembly rate lumps intermediate steps and order.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class MRPS33Import(Component):
    source = (
        "R03 Q9Y291 row 768735, mitochondrial translation. Follow a finite "
        "precursor pulse through pooled import and processing. Borrow the "
        "illustrative 0.7/T from MRPS10 import, assuming comparable delivery "
        "times. Omit ongoing supply and protein turnover in this pulse."
    )
    precursor: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    transfer = parameter(0.7 / T, nonnegative=True)
    deliver = flow(source=precursor, target=imported, rate=transfer * precursor)


precursor = cell.stock(cytosol, "mrps33_precursor", U)
imported = cell.stock(matrix, "mrps33_free", U)
uptake = MRPS33Import(precursor=precursor, imported=imported)
parts: tuple[Component, ...] = (uptake,)
# One assumed precursor equivalent for each starting incomplete particle.
start: dict[Stock, Quantity] = {precursor: 1 * U, imported: 0 * U}
