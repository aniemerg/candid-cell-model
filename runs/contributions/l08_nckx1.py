"""O60721 RHEA:69967. doi:10.1152/physiol.00001.2007,
rod outer segment NCKX1 contributes to calcium extrusion alongside
cGMP-gated channels. Assume the existing rod channel and exchanger
share the same well-mixed pools. Omit physical tethering.

MAR01529. Schnetkamp & Szerencsei (1991) and Prinsen et al.
(2002) motivate ammonium substitution at the potassium site.
For the rod cohort only assume equal effective affinity, buffered
pH and NH4+ dominance in accessible ammonia pools. Compare K
redistribution as ammonia varies with RHAG absent. Each paired
Ca extrusion moves one nitrogen or one K, never both.

At fixed cGMP and CNGA1/B1 compare net calcium loss, sodium pump
demand and K redistribution. Extrusion moves four Na inward per
Ca and K outward, hence one net positive charge enters. Count
each ion separately across the two pools.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, move, parameter, reads_amount
from runs.contributions.l08_nckx3 import Nckx3, calcium, bath, sodium_in, sodium_out, potassium_in, potassium_out
from runs.contributions.l06_loxl2 import ammonium as external
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RodExchange(Nckx3):
    source = (
        "Borrow NCKX3 symmetric binding and forward 0.5/T turnover. "
        "Bias reverse turnover by exp(F Vm/RT), about 0.22 at assumed "
        "fixed -40 mV and 310 K. Preserve both possible directions, "
        "without attributing the voltage to a simulated photocurrent."
    )
    bias = parameter(0.22, within=(0.001, 1000))
    admit = cycle(rate=bias * Nckx3._scale * Nckx3._i * Nckx3._i * Nckx3._b,
                  per_cycle=[move(4, Nckx3.ni, Nckx3.no), move(1, Nckx3.co, Nckx3.ci),
                             move(1, Nckx3.ko, Nckx3.ki)], publish_extent=True)


class RodAmmonium(RodExchange):
    source = "Share both faces between K and ammonium. Retain rod voltage bias."
    ai: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    _am = Nckx3.ci / Nckx3.calcium_scale * ai / Nckx3.potassium
    _bm = Nckx3.co / Nckx3.calcium_scale * ao / Nckx3.potassium
    _available = Nckx3.turnover * Nckx3.active / (
        1 + Nckx3._i * Nckx3._i + (Nckx3.ki + ai) / Nckx3.potassium + Nckx3._a + _am
    ) / (
        1 + Nckx3._o * Nckx3._o + (Nckx3.ko + ao) / Nckx3.potassium + Nckx3._b + _bm
    )
    _out = _available * Nckx3._o * Nckx3._o
    _in = RodExchange.bias * _available * Nckx3._i * Nckx3._i
    extrude = cycle(rate=_out * Nckx3._a,
                    per_cycle=[move(4, Nckx3.no, Nckx3.ni), move(1, Nckx3.ci, Nckx3.co),
                               move(1, Nckx3.ki, Nckx3.ko)], publish_extent=True)
    admit = cycle(rate=_in * Nckx3._b,
                  per_cycle=[move(4, Nckx3.ni, Nckx3.no), move(1, Nckx3.co, Nckx3.ci),
                             move(1, Nckx3.ko, Nckx3.ki)], publish_extent=True)
    nitrogen_out = cycle(rate=_out * _am,
                         per_cycle=[move(4, Nckx3.no, Nckx3.ni), move(1, Nckx3.ci, Nckx3.co),
                                    move(1, ai, ao)], publish_extent=True)
    nitrogen_in = cycle(rate=_in * _bm,
                        per_cycle=[move(4, Nckx3.ni, Nckx3.no), move(1, Nckx3.co, Nckx3.ci),
                                   move(1, ao, ai)], publish_extent=True)


carrier = cell.stock(cytosol, "rod_outer_segment_nckx1", U)
route = RodAmmonium(active=carrier, ai=ammonium, ao=external, ni=sodium_in, no=sodium_out, ci=calcium,
                    co=bath, ki=potassium_in, ko=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional rod outer segment pulse."),
    degradation(carrier, 0.1 / T, source="Borrow NCKX3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
