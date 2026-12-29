"""MAR04675 RHEA:28583. Select matrix NME6 in RCC1L complex
rather than mixing IMS and matrix nucleotide pools. Human-GEM
proposes dUDP specifically. PMIDs 37439264 and 37770567 support
the broader mitochondrial pyrimidine role. Direct dUDP kinetics
for this complex remain uncertain. Limit to a local dUDP pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_dut_m import dutp
from runs.contributions.l03_nme6 import active, atp_m, adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixDeoxyuridineTransfer(Component):
    source = (
        "Borrow CDP dilute input coefficient from l03_nme6 and "
        "reuse the same catalytic sites at low combined load. Assume "
        "Mg and rapid dUTP removal favor net forward flux."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=k * enzyme * acceptor * atp,
                     per_cycle=[move(1, acceptor, product), move(1, atp, adp)], publish_extent=True)


dudp = cell.stock(matrix, "dudp", U)
route = MatrixDeoxyuridineTransfer(enzyme=active, acceptor=dudp, product=dutp, atp=atp_m, adp=adp_m)
parts: tuple[Component, ...] = (route,)
# At equal ATP and dUDP vary DUT-M. Complete passage costs one ATP
# to ADP and supplies one dUMP plus one PPi. No de novo dUDP assumed.
start: dict[Stock, Quantity] = {dudp: 0 * U}
