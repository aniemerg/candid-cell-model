"""Q9NQ90 RHEA:29823. Olfactory ciliary ANO2, PMID 19474308.
PMC5626357 Fig 3 reports Ca half responses at -50 mV of 4.9 µM
for expressed TMEM16B and 4.7 µM for native currents. Use 4.9 U
at 1 µM/U with bulk cytosolic calcium as a ciliary proxy. One
pore per protomer in mature dimers. Omit local Ca gradients.

At equal A2/A4/B1b opening compare chloride loss and NKCC1 supply
with and without NCKX4 clearance. Apply the clamp only to ANO2.
Count chloride on both sides and no Ca withdrawal by sparse pores.
No voltage trajectory, second neuron or sensory output inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnoTwo(Component):
    source = (
        "Borrow ANO1 effective slope two and outward permeability. "
        "Assume equal volumes and inward/outward Cl rate constant "
        "ratio exp(F Vm/RT) = 0.154 at -50 mV and 310 K. "
        "Shared allocation can shift apparent reversal."
    )
    pores: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    half = parameter(4.9 * U, within=(0.001, 1000))
    permeability = parameter(0.45 / (U * T), nonnegative=True)
    bias = parameter(0.154, nonnegative=True)
    _rate = permeability * pores * ca * ca / (half * half + ca * ca)
    export = flow(source=ci, target=co, rate=_rate * ci, publish_total=True)
    entry = flow(source=co, target=ci, rate=bias * _rate * co, publish_total=True)


active = cell.stock(cytosol, "olfactory_ano2_pores", U)
# Bound to a name so l05_ip4_chloride can restrain its two fluxes.
route = AnoTwo(pores=active, ca=calcium, ci=chloride_in, co=chloride_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional ciliary delivery in pore equivalents."),
    degradation(active, 0.1 / T, source="Borrow ANO1 10 T mean residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
