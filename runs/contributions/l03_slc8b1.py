"""R03 Q6J4K2 rows 485298-99 support mitochondrial Ca transport.
The historical Na assignment (485283, 485285-88) conflicts with direct
structural and functional evidence for H/Ca transport in PMID 40931067.
Select proton coupling. Do not infer a Na flux from bulk mitochondrial
exchange. Model both directions with buffered proton activities.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l03_uniporter import matrix_calcium, calcium
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProtonCalciumExchange(Component):
    source = (
        "Assume 2 H inward per Ca outward as for GHITM. Electroneutral "
        "exchange draws no electrical gradient equivalents. Use equal "
        "effective volumes and an assumed twofold outer:inner H activity "
        "ratio, so net release vanishes at outside Ca = 4 x inside Ca "
        "before allocation. Borrow GHITM 4 T outward residence and MCU "
        "2/T sharing ceiling. Net H entry is twice outward less inward "
        "Ca totals, with both proton reservoirs externally buffered."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    outer_h = parameter(2, nonnegative=True)
    exchange = parameter(0.0625 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(inside, capacity=limit * inside, grant=proportional)
    release = flow(source=inside, target=outside,
                   rate=exchange * carrier * inside * outer_h * outer_h, publish_total=True)
    reverse = flow(source=outside, target=inside, rate=exchange * carrier * outside, publish_total=True)


active = cell.stock(matrix, "active_slc8b1", U)
transport = ProtonCalciumExchange(carrier=active, inside=matrix_calcium, outside=calcium)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced membrane insertion at unit capacity.")
loss = degradation(active, 0.1 / T, source="Borrow illustrative GHITM 10 T lifetime.")
parts: tuple[Component, ...] = (transport, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
