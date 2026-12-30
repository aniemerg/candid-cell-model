"""Q9NPG2. Use reverse RHEA:77711 for deoxygenated ferrous
human neuroglobin per PMID 21296891. Select cytosolic location
and keep nitrite distinct from the IMS SUOX tracer. Compare
NO delivery to the preoxygenated cytoglobin cohort only during
a short pulse, without specifying a ferric NGB reductase.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cygb import nitric_oxide
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuroglobinPartition(Component):
    source = (
        "Closed heme-loaded cohort. Assume reversible oxygen "
        "binding with unit apparent midpoint and one T residence. "
        "Borrow SUOX 1 T nitrite scale at unit input. Fold "
        "coordination dynamics into the effective encounter rate. "
        "Buffer water and protons."
    )
    ferrous: Stock = reads_amount(U)
    oxy: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    nitrite: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * ferrous * gas, per_cycle=[move(1, ferrous, oxy), spend(1, gas)])
    unbind = cycle(rate=release * oxy, per_cycle=[move(1, oxy, ferrous), form(1, gas)])
    reduce = cycle(
        rate=activity * ferrous * nitrite,
        per_cycle=[move(1, ferrous, ferric), move(1, nitrite, product)], publish_extent=True,
    )


ferrous, oxy, ferric, nitrite = (
    cell.stock(cytosol, name, U) for name in ("deoxy_ngb", "oxy_ngb", "ferric_ngb", "nitrite")
)
route = NeuroglobinPartition(ferrous=ferrous, oxy=oxy, ferric=ferric,
                             gas=oxygen, nitrite=nitrite, product=nitric_oxide)
# At equal nitrite vary ferrous NGB. Each NO generated leaves one
# ferric heme. Count all three heme states in the protein balance.
parts: tuple[Component, ...] = (
    route, Access(pool=ferrous).named("deoxy_ngb_access"),
    # This reduction and CYB5B in l03_cyb5b_nitrite both draw on nitrite.
    Access(pool=nitrite).named("cytosolic_nitrite_access"),
)
# The CYB5R3 experiment supplies a 0.5 U illustrative nitrite pulse.
start: dict[Stock, Quantity] = {ferrous: 0 * U, oxy: 0 * U, ferric: 0 * U, nitrite: 0.5 * U}
