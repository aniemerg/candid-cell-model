"""P48751 RHEA:72363. PMID 19692653, CNS protein association
and HEK293 AE3fl transport with CA XIV. Use the observed maximum
120% increase as an illustrative upper bound on local facilitation.
Assume rapid association at low AE3 abundance. Attribute the gain
to unresolved local activity at fixed bulk substrate, which could
overestimate stimulation if bulk conversion explains the full effect.

Compare CA XIV supply at equal outside CO2 and AE3. Track KCC2
chloride export and NBCn1 bicarbonate competition. One Cl exchanged
per bicarbonate. Include extracellular carbon dioxide in base balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc4a7 import outside
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_aqp6 import bicarbonate
from runs.contributions.l11_ca4 import CarbonHydration, gas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AeThree(Component):
    source = (
        "Borrow DRA symmetric exchange with 1 U affinity scales and "
        "1/T turnover. Assume half maximal gain at 1 U accessible "
        "CA XIV. Apply it equally in both directions."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    gain = parameter(1.2, nonnegative=True)
    _capacity = turnover * carrier * (1 + gain * enzyme / (1 * U + enzyme))
    _rate = _capacity / ((1 * U + ci + bi) * (1 * U + co + bo))
    exit_base = cycle(rate=_rate * bi * co, per_cycle=[move(1, bi, bo), move(1, co, ci)],
                      publish_extent=True)
    enter_base = cycle(rate=_rate * bo * ci, per_cycle=[move(1, bo, bi), move(1, ci, co)],
                       publish_extent=True)


carrier = cell.stock(cytosol, "surface_ae3fl", U)
enzyme = cell.stock(cytosol, "surface_active_ca14", U)
route = AeThree(carrier=carrier, enzyme=enzyme, ci=chloride_in, co=chloride_out,
                bi=bicarbonate, bo=outside)
# Borrow CA IV bulk turnover and 20:1 buffered equilibrium as proxies.
hydration = CarbonHydration(enzyme=enzyme, gas=gas, base=outside).named("ca14_hydration")
parts: tuple[Component, ...] = (
    route, hydration, Access(pool=gas).named("external_co2_access"),
    *(synthesis(p, 0 * U / T, source="Optional neural surface pulse.") for p in (carrier, enzyme)),
    *(degradation(p, 0.1 / T, source="Borrow CA IV 10 T residence.") for p in (carrier, enzyme)),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, enzyme: 0 * U}
