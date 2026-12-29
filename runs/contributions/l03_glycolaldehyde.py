"""MAR08778 RHEA:20002 assigns P05091 among several alternatives.
Trace a low glycolaldehyde pulse from ALDOB with conditional matrix
access. Reuse assembled ALDH2 and the glycolate product of GRHPR.
Neither isoform contribution nor membrane permeability is resolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.destinations import tetramer
from runs.contributions.l03_matrix_grhpr import glycolate
from runs.contributions.l03_oxidation import AldehydeOxidation, nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_xylulose1p import aldehyde
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class GlycolaldehydeAccess(Component):
    source = (
        "Conditional neutral solute exchange. Equal effective volumes, "
        "no assigned carrier or driving force. Set permeability to "
        "1/T to compare equilibration on the ALDOB turnover timescale."
    )
    cyt: Stock = reads_amount(U)
    mat: Stock = reads_amount(U)
    permeability = parameter(0 / T, nonnegative=True)
    enter = flow(source=cyt, target=mat, rate=permeability * cyt)
    leave = flow(source=mat, target=cyt, rate=permeability * mat)


class GlycolaldehydeOxidation(AldehydeOxidation):
    source = (
        "Borrow general ALDH2 dilute rate 0.4/(U² T). Buffer water "
        "and H+. Ignore occupancy competition with other aldehydes."
    )


inside = cell.stock(matrix, "glycolaldehyde", U)
exchange = GlycolaldehydeAccess(cyt=aldehyde, mat=inside)
route = GlycolaldehydeOxidation(enzyme=tetramer, substrate=inside, product=glycolate, oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    exchange, route, Access(pool=aldehyde).named("cytosolic_glycolaldehyde_access"),
    Access(pool=inside).named("matrix_glycolaldehyde_access"),
)
# Each oxidation withholds one C2 from xylulose-1-phosphate recovery
# and returns one NADH without spending NADPH as GRHPR would.
start: dict[Stock, Quantity] = {inside: 0 * U}
