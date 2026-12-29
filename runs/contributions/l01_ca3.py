"""Compare cytosolic bicarbonate available to YRDC at matched CO2 and
CA2 with and without CA3. Count vesicular gas and exported or assimilated
carbon when closing the balance. Each direction moves one carbon.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleHydration(Component):
    source = (
        "P07451 RHEA:10748, PMID 17826101 recombinant human CA III CO2 "
        "hydration at 20 C pH 7.5. 13000/s divided by 250000/M/s gives "
        "0.052 M Km. Assume 1 mM CO2 per U at fixed volume. Use illustrative "
        "1/T saturating turnover, giving ~1/52 the CA2 low-gas slope, "
        "consistent in direction only. With protons and water buffered "
        "match CA2 10:1 bicarbonate/gas equilibrium and assume symmetric "
        "product occupancy after scaling by that ratio."
    )
    enzyme: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    km = parameter(52 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme / (km + carbon + 0.1 * base)
    hydrate = flow(source=carbon, target=base, rate=_capacity * carbon, publish_total=True)
    dehydrate = flow(source=base, target=carbon, rate=_capacity * base * 0.1, publish_total=True)


active = cell.stock(cytosol, "active_ca3", U)
parts: tuple[Component, ...] = (
    MuscleHydration(enzyme=active, carbon=gas, base=bicarbonate),
    synthesis(active, 0 * U / T, source="Optional muscle-enriched CA3 cohort only."),
    degradation(active, 0.05 / T, source="Borrow CA2 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
