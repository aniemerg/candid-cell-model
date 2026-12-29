"""Reactome R-HSA-8949145. Count available VDAC1 and VDAC3
channels plus two pores per free VDAC2 dimer. Assume equal low
voltage permeability and unavailable TOM-bound VDAC2. Neglect
competition with anions. Preserve equal effective Ca capacities
as in LETM1 for the pulse, without inferring physical volumes.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium as bulk
from runs.contributions.l03_uniporter import calcium
from runs.contributions.l03_vdac1 import channel
from runs.contributions.l03_vdac3 import active
from runs.contributions.l03_pink1_tom import vdac_pair
from runs.contributions.l09_turnover import Access


class CalciumPores(Component):
    source = (
        "Borrow chloride mixing time 0.5 T at one open monomer "
        "in either direction. Assume negligible OMM voltage."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    conductance = parameter(2 / (U * T), nonnegative=True)
    _rate = conductance * (first + 2 * second + third)
    inward = flow(source=bulk, target=local, rate=_rate * bulk, publish_total=True)
    outward = flow(source=local, target=bulk, rate=_rate * local, publish_total=True)


# At fixed bulk input compare SERCA and MCU access with varying
# available pores. Include local and MICU3-bound Ca in the balance.
parts: tuple[Component, ...] = (
    CalciumPores(first=channel, second=vdac_pair, third=active, bulk=bulk, local=calcium),
    Access(pool=calcium).named("ims_calcium_access"),
)
start: dict[Stock, Quantity] = {}
