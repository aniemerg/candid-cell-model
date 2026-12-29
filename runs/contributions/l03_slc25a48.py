"""R03 Q6ZT89 499951-52, 499961 (IDA). Human mitochondrial uptake
(PMID 38977856 and 39084256) motivates an inward choline pulse.
Read the same free choline as CHKB. Assume rapid outer membrane
equilibration, negligible efflux and buffered electrochemical drive.
The matrix stock counts arrivals before subsequent oxidation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l06_chkb import choline
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixCholineTransport(Component):
    source = (
        "Q6ZT89. Borrow the 1 U choline scale of CHKB, assuming saturation "
        "and 0.5 U/T influx at unit substrate and carrier. Allocate common "
        "choline at up to 2/T proportionally among uptake and kinases."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(outside, capacity=limit * outside, grant=proportional)
    enter = flow(source=outside, target=inside,
                 rate=turnover * carrier * outside / (outside + 1 * U), publish_total=True)


active = cell.stock(matrix, "active_slc25a48", U)
imported = cell.stock(matrix, "choline", U)
transport = MatrixCholineTransport(carrier=active, outside=choline, inside=imported)
supply = synthesis(active, 0.05 * U / T, source="Assume steady inner membrane insertion.")
loss = degradation(active, 0.05 / T, source="Borrow synthetic SLC25A20 20 T lifetime.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Match unit reference carrier capacity. Follow only the new choline pulse.
start: dict[Stock, Quantity] = {active: 1 * U, imported: 0 * U}
