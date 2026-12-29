"""MAR06826 in its deiodinating direction. P55073 PMID 7593630
supports human DIO3 inner-ring removal. Use the UniProt apparent
T3 Km 3.1 nM at DIO1 scale 1 micromolar/U. Assume 1/T turnover at
1 U reduced thioredoxin and low T4 occupancy. Use the same dimer
and reductant as T4 removal. TXNRD1 supplies reducing equivalents.
No iodide-driven hormone synthesis inferred. Each T3 diverted from
nuclear entry yields one shared 3,3'-T2 for SULTs plus one iodide.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l01_dio3 import dio3, reduced, oxidized, iodide
from runs.contributions.l11_dio1 import product, inactive


class InnerRingT3(Component):
    source = __doc__
    dio3: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    iodide: Stock = reads_amount(U)
    t3: Stock = reads_amount(U)
    t2: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.0031 * U, within=(0.00001, 1000))
    clear = cycle(
        rate=activity * dio3 * reduced * t3 / (half + t3),
        per_cycle=[spend(1, t3), spend(1, reduced), form(1, t2),
                   form(1, oxidized), form(1, iodide)], publish_extent=True,
    )



reaction = InnerRingT3(
    dio3=dio3,
    reduced=reduced,
    oxidized=oxidized,
    iodide=iodide,
    t3=product,
    t2=inactive,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {

}
