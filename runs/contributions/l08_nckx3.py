"""Q9HC58 RHEA:69967. Human NCKX3 at the plasma membrane.
PMIDs 11294880 and 26631410 support K-dependent exchange and
reverse uptake. Adopt four Na per Ca plus K in either direction.
At matched Ca compare SERCA and Na/K pump demand when the same
K total is shifted outside. Count each ion on both sides. One net
positive charge enters per Ca extruded at clamped zero voltage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import potassium_in, potassium_out, sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nckx3(Component):
    source = (
        "Use low mM external K dependence (PMID 26631410) as 1 U "
        "at assumed 1 mM/U. Mirror K binding internally, with Ca binding after K. Assume equal "
        "volumes and symmetric fully loaded Na and Ca/K states with "
        "reference amounts 4 U Na and 1 U Ca as in NCKX5. Choose "
        "0.5/T so 4 U external Na, 1 U internal Ca and 2 U internal K "
        "give NCKX5 reference 0.1/T in absence of opposing loads."
    )
    active: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    sodium = parameter(4 * U, within=(0.001, 1000))
    calcium_scale = parameter(1 * U, within=(0.001, 1000))
    potassium = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    _i = ni / sodium * ni / sodium
    _o = no / sodium * no / sodium
    _a = ci / calcium_scale * ki / potassium
    _b = co / calcium_scale * ko / potassium
    _scale = turnover * active / (1 + _i * _i + ki / potassium + _a) / (1 + _o * _o + ko / potassium + _b)
    extrude = cycle(rate=_scale * _o * _o * _a,
                    per_cycle=[move(4, no, ni), move(1, ci, co), move(1, ki, ko)], publish_extent=True)
    admit = cycle(rate=_scale * _i * _i * _b,
                  per_cycle=[move(4, ni, no), move(1, co, ci), move(1, ko, ki)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_nckx3", U)
route = Nckx3(active=carrier, ni=sodium_in, no=sodium_out, ci=calcium, co=bath,
              ki=potassium_in, ko=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional surface cohort."),
    degradation(carrier, 0.1 / T, source="Borrow NCKX5 10 T mean residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
