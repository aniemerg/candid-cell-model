"""O43570 RHEA:10748. PMIDs 21035102 and 15686894, human
CA XII apparent Km 12 mM for CO2 hydration. At the CA IV bath
scale of 1 mM/U this gives 12 U for gas. Borrow 26 U for reverse
substrate saturation from CA IV, not a CA XII measurement. Assume
a common buffered pH 7.4 equilibrium ratio of 20, with protons
and water implicit. Use the CA IV dilute 1/T scale at 1 U active
surface zinc enzyme. Purified seconds do not calibrate T.

Vary CA XII at fixed CA IV and CA XIV, compare NBCn1 entry and
AE3 exchange. Track bath CO2 plus bicarbonate with transport.
Use the existing CO2 allocation in l08_ae3 and bath base allocation."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow
from runs.contributions.l11_ca4 import gas, outside


class CaTwelve(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    half = parameter(12 * U, within=(0.001, 1000))
    reverse_half = parameter(26 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    _effective = activity * active / (1 + gas / half + base / reverse_half)
    hydrate = flow(source=gas, target=base, rate=_effective * gas, publish_total=True)
    dehydrate = flow(source=base, target=gas, rate=_effective * base / 20, publish_total=True)


active = cell.stock(cytosol, "surface_holo_ca12", U)
reaction = CaTwelve(
    active=active,
    gas=gas,
    base=outside,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
