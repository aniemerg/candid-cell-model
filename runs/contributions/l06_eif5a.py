"""Supply an optional late elongation cohort by reserving engaged
ribosomes separately. Compare hypusinated eIF5A levels with equal PAT1
input. Count one completed chain and one recycled proline tRNA per
passage. Slow transfer alone does not route ribosomes to quality control.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_pat1 import empty, charged
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProlinePassage(Component):
    source = (
        "Human-GEM 2.2.0 MAR05146: cytosolic EPRS1 on l06_pat1 already "
        "charges tRNA-Pro with ATP to AMP and PPi. PMC5499558 supports "
        "eIF5A-sensitive elongation, with no restriction to proline. "
        "Assume one limiting proline transfer, remaining elongation and "
        "termination rapid, elongation factors and GTP buffered. Use "
        "active hypusinated eIF5A only. Assume 0.5/T basal and up to "
        "1/T extra at unit charged tRNA, with 1 U half activation."
    )
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    reusable: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    basal = parameter(0.5 / (U * T), nonnegative=True)
    assisted = parameter(1 / (U * T), nonnegative=True)
    _rate = basal + assisted * enzyme / (enzyme + 1 * U)
    complete = cycle(rate=_rate * loaded * engaged,
                     per_cycle=[move(1, loaded, returned), move(1, engaged, reusable),
                                form(1, product)], publish_extent=True)


active = cell.stock(cytosol, "hypusinated_eif5a", U)
engaged = cell.stock(cytosol, "late_proline_demand_80s", U)
product = cell.stock(cytosol, "completed_proline_demand_chains", U)
elongation = ProlinePassage(enzyme=active, loaded=charged, returned=empty,
                            engaged=engaged, reusable=free, product=product)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced supply including maturation.")
loss = degradation(active, 0.05 / T, source="Borrow EPRS1 lifetime of 20 T.")
parts: tuple[Component, ...] = (elongation, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, engaged: 0 * U, product: 0 * U}
