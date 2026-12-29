"""R-HSA-8943987 and Wu et al. PMID 15234972. Human SCUBE3
oligomerization and cell-surface association. Conditional extracellular
pulse where both proteins are available. Only free SCUBE3 is accessible
to l09_scube3 by assumption. Include two copies per homo and one per
mixed assembly in the CUB balance, alongside protease-bound forms.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_scube3 import intact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScubeAssembly(Component):
    source = (
        "Use the first dimer as the minimum oligomer. Equal encounter "
        "coefficients as for MMP docking with identical-pair correction. "
        "Assume 10 T residence on the surface, twice the proteolytic "
        "processing time to represent stable association."
    )
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    homo: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    mix = cycle(rate=contact * one * three,
                per_cycle=[spend(1, one), spend(1, three), form(1, mixed)], publish_extent=True)
    separate = cycle(rate=off * mixed,
                     per_cycle=[spend(1, mixed), form(1, one), form(1, three)])
    pair = cycle(rate=contact * three * three / 2,
                 per_cycle=[spend(2, three), form(1, homo)])
    split = cycle(rate=off * homo, per_cycle=[spend(1, homo), form(2, three)])


one = cell.stock(cytosol, "external_scube1", U)
mixed = cell.stock(cytosol, "surface_scube1_scube3", U)
homo = cell.stock(cytosol, "surface_scube3_pair", U)
parts: tuple[Component, ...] = (ScubeAssembly(one=one, three=intact, mixed=mixed, homo=homo),)
start: dict[Stock, Quantity] = {one: 0 * U, mixed: 0 * U, homo: 0 * U}
