"""Compete with matrix aconitase using a finite exchange partner.

R03 P53007 row 303217 (IDA). PMC9792894 section on SLC25A1 describes
electroneutral exchange of one proton plus citrate for one malate.
Buffer the proton and collapse outer membrane transit. Use the same
effective volume on both sides and omit pH bias and alternative partners.
This limits the comparison to carbon partitioning under matched pH.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_pdk4 import citrate
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CitrateMalateExchange(Component):
    source = (
        "Assume symmetric dilute exchange with 0.5/T fractional passage "
        "at unit carrier and counter-substrate to match unit-pool citrate "
        "formation. Share matrix citrate proportionally above 1 pool/T."
    )
    carrier: Stock = reads_amount(U)
    citrate_m: Stock = reads_amount(U)
    citrate_c: Stock = reads_amount(U)
    malate_c: Stock = reads_amount(U)
    malate_m: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(citrate_m, capacity=ceiling * citrate_m, grant=proportional)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    export = cycle(
        rate=activity * carrier * citrate_m * malate_c,
        per_cycle=[spend(1, citrate_m), spend(1, malate_c), form(1, citrate_c), form(1, malate_m)],
        publish_extent=True,
    )
    back = cycle(
        rate=activity * carrier * citrate_c * malate_m,
        per_cycle=[spend(1, citrate_c), spend(1, malate_m), form(1, citrate_m), form(1, malate_c)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a1", U)
citrate_c = cell.stock(cytosol, "citrate", U)
malate_c = cell.stock(cytosol, "malate", U)
malate_m = cell.stock(matrix, "malate", U)
exchange = CitrateMalateExchange(carrier=active, citrate_m=citrate, citrate_c=citrate_c,
                                 malate_c=malate_c, malate_m=malate_m)
supply = synthesis(active, 0.05 * U / T, source="Assume insertion balances loss at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume slow 20 T membrane lifetime.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# A finite 1 U malate pulse competes for citrate as it becomes available.
# At zero counter-substrate the forward demand vanishes.
start: dict[Stock, Quantity] = {
    active: 1 * U, citrate_c: 0 * U, malate_c: 1 * U, malate_m: 0 * U,
}
