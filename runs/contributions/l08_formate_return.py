"""Human-GEM 2.2.0 MAR04944. Retain the reversible transport
equation without attributing a mitochondrial pore to the reduced
folate carrier SLC19A1. l03_pdf already exports free formate. Treat
net membrane access as effective permeability with unknown molecular
identity and buffered speciation.

Compare cytosolic MTHFD1 capture after matched LSS input with and
without backflow. Include the initial free pools and subtract cumulative
return from export in the PDF balance. No intact folate is transferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_pdf import carbon, formate


class FormateReturn(Component):
    source = (
        "Assume equal effective volumes and identical permeability "
        "on both sides, matching l03_pdf 2/T exit. This is a lumped "
        "first-order transport rate, without a protein abundance estimate."
    )
    cyt: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    permeability = parameter(2 / T, nonnegative=True)
    entry = flow(source=cyt, target=matrix, rate=permeability * cyt, publish_total=True)


route = FormateReturn(cyt=formate, matrix=carbon)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
