"""A ciliary cAMP sink competes with intercellular cAMP passage.

Compare neighbor cAMP and cytosolic PKA activation at fixed cyclase
input with and without ciliary PDE4C. Count bulk, ciliary and neighboring
cAMP together, adding one AMP per hydrolysis. Assume rapid AMP return.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l08_dynein2 import cilium
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CiliaryHydrolysis(Component):
    source = (
        "Q08493 RHEA:25277. PMID 21670265 supports ciliary PDE4C in "
        "renal epithelia. PMID 7843419, human PDE4C expressed in yeast: "
        "cAMP Km 1.5 µM. Assume 1 U bulk cAMP maps to 1 µM and the "
        "effective ciliary volume is 0.01 of bulk, giving 0.015 U local "
        "Km. The reported 37 nmol/min/mg lacks calibration to active "
        "site U and T. Use 1/T per site, buffered water and protons. "
        "Assume 1/T diffusive return and 2/T shared access ceilings."
    )
    bulk: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    exchange = parameter(1 / T, nonnegative=True)
    maximum = parameter(1 / T, nonnegative=True)
    km = parameter(0.015 * U)
    ceiling = parameter(2 / T, nonnegative=True)
    cytosolic = share(bulk, capacity=ceiling * bulk, grant=proportional)
    ciliary = share(local, capacity=ceiling * local, grant=proportional)
    enter = flow(source=bulk, target=local, rate=0.01 * exchange * bulk)
    leave = flow(source=local, target=bulk, rate=exchange * local)
    hydrolyze = cycle(rate=maximum * enzyme * local / (km + local),
                      per_cycle=[move(1, local, product)], publish_extent=True)


local = cell.stock(cilium, "camp", U)
active = cell.stock(cilium, "active_pde4c", U)
route = CiliaryHydrolysis(bulk=camp, local=local, enzyme=active, product=amp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional ciliary pulse without sustained delivery."),
    degradation(active, 0.05 / T, source="Borrow INPP5E illustrative 20 T ciliary residence."),
)
start: dict[Stock, Quantity] = {local: 0 * U, active: 0 * U}
