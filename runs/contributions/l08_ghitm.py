"""TMBIM5 (GHITM) counterflux to the existing mitochondrial uniporter.

Q9H3K2 rows 682382 and 682383 both cite PMID 36321428. That study found
a K+/H+ exchange phenotype with altered LETM1 complexes, while reconstituted
TMBIM5 and permeabilized HEK cells support pH-dependent calcium transport.
Model matrix Ca2+ exit and H+ entry. Leave direct K+ transport and coupling
to LETM1 unresolved. Assume rapid outer membrane equilibration.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_uniporter import matrix_calcium
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CalciumReturn(Component):
    source = (
        "PMC9724676. Assume buffered proton activities on both sides and "
        "a favorable chemical gradient during a brief matrix load. Approximate "
        "an electroneutral 2 H+ entry per Ca2+ exit, so no extra electrical "
        "debit after MCU entry. Proton transfer equals twice the published "
        "Ca2+ total. Actual coupling and kinetics unresolved. Assume one "
        "4 T observation per mean residence at 1 U active transporter."
    )
    active: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    exchange = parameter(0.25 / (U * T), nonnegative=True)
    release = flow(source=inside, target=outside, rate=exchange * active * inside, publish_total=True)


active = cell.stock(matrix, "active_inner_membrane_ghitm", U)
transport = CalciumReturn(active=active, inside=matrix_calcium, outside=calcium)
supply = synthesis(active, 0.1 * U / T, source="Illustrative net import and insertion at steady supply.")
loss = degradation(active, 0.1 / T, source="Assume same 10 T lifetime as inner membrane SLC4A11.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Matrix Ca2+ changes by cumulative MCU import less this return in the two-route case.
start: dict[Stock, Quantity] = {active: 1 * U}
