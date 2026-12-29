"""Optional BEST1 subunits in a chloride-permeable membrane.

O76090 78995-6 (IDA, GO:0005229). PMC8496536 Table 1: hBest1 in HEK293
whole-cell recordings at +80 mV, Ca EC50 141 nM and Hill slope 3.7.
Round to fourth power and assume 1 U exchangeable Ca at half activation.
No absolute concentration conversion. Use pentameric architecture and
approximate rapid binding without calcium sequestration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BestrophinExchange(Component):
    source = (
        "Assume maturation and insertion in 2 T and stable channels during "
        "the pulse. At negligible electrical bias and equal reference volumes "
        "use opposed chloride flows, permeability 20% of the shared access "
        "rate per open unit. NCC senses redistribution and can change sodium "
        "pump demand. No direct ATP debit or predicted epithelial polarity."
    )
    subunits: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    insertion = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    _fourth = ca * ca * ca * ca
    _open = pores * _fourth / (_fourth + half * half * half * half)
    assemble = cycle(rate=insertion * subunits / 5,
                     per_cycle=[spend(5, subunits), form(1, pores)])
    inward = flow(source=outside, target=inside, rate=permeability * _open * outside,
                  publish_total=True)
    outward = flow(source=inside, target=outside, rate=permeability * _open * inside,
                   publish_total=True)


subunits = cell.stock(cytosol, "best1_subunits", U)
pores = cell.stock(cytosol, "surface_best1_pentamers", U)
exchange = BestrophinExchange(subunits=subunits, pores=pores, ca=calcium,
                              inside=chloride_in, outside=chloride_out)
parts: tuple[Component, ...] = (exchange,)
# Supply subunits and a calcium pulse. Count subunits + 5 * pores.
start: dict[Stock, Quantity] = {subunits: 0 * U, pores: 0 * U}
