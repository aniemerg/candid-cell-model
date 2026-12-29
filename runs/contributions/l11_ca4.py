"""Optional GPI-anchored CA IV on the bath side of the plasma membrane.

At equal outside carbon, compare a CO2 pulse with bicarbonate. Follow
NBCn1 sodium cotransport and DRA exchange. Outside CO2 plus bicarbonate
changes only by net membrane transport, not by either catalytic direction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_slc4a7 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CarbonHydration(Component):
    source = (
        "P22748 RHEA:10748. PMID 9054574 human CA IV, apparent Km "
        "22 mM CO2 and 26 mM bicarbonate per UniProt. Assume 1 U means "
        "1 mM in this fixed bath. Use a shared reversible denominator "
        "and buffered water and protons. At assumed pH 7.4 and effective "
        "pKa 6.1 choose equilibrium base:CO2 of 20. Scale dilute hydration "
        "to 1/T at unit enzyme, twice NBCn1 reference. No mapping from "
        "purified turnover to model time. Existing bath allocation can "
        "limit realized dehydration when transport competes."
    )
    enzyme: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _effective = activity * enzyme / (1 + gas / (22 * U) + base / (26 * U))
    hydrate = flow(source=gas, target=base, rate=_effective * gas, publish_total=True)
    dehydrate = flow(source=base, target=gas, rate=_effective * base / 20, publish_total=True)


enzyme = cell.stock(cytosol, "surface_gpi_ca4", U)
gas = cell.stock(cytosol, "co2_outside", U)
route = CarbonHydration(enzyme=enzyme, gas=gas, base=outside)
# The zinc-loaded enzyme the event names is now produced by secretory
# metalation in l08b_ca4_zinc, which supplies apo chains and draws Golgi
# zinc. The optional zero-rate synthesis that stood here is removed so the
# holo stock keeps one producer; pulse the apo chains there instead.
loss = degradation(enzyme, 0.1 / T, source="Borrow NBCn1 surface lifetime of 10 T.")
parts: tuple[Component, ...] = (route, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, gas: 0 * U}
