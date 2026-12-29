"""Optional proximal-tubule apical urate/lactate exchange.

Treat the MCT bath as lumen for this comparison. An outside urate
pulse draws on intracellular LDH product and changes HCAR1 exposure.
Each net urate gained exports one lactate without direct proton use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l10_mct1 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UrateExchange(Component):
    source = (
        "Q9Y226 RHEA:72003. PMID 35462902 human renal apical OAT10, "
        "urate apparent Km 558 micromolar at pH 6.4. Assume fixed acidic "
        "bath, 1 U urate per mM in equal reference volumes, symmetric "
        "affinities and a 1 U lactate scale. Borrow external urate Km "
        "as carrier occupancy scale only, no orotate affinity transfer. "
        "Assume 1/T saturated turnover and competing anions per face. "
        "Use MCT1 and MCT4 lactate allocations."
    )
    carrier: Stock = reads_amount(U)
    urate_o: Stock = reads_amount(U)
    urate_i: Stock = reads_amount(U)
    lactate_o: Stock = reads_amount(U)
    lactate_i: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.558 * U, within=(0.001, 1000))
    _uo = urate_o / half
    _ui = urate_i / half
    _lo = lactate_o / (1 * U)
    _li = lactate_i / (1 * U)
    _scale = turnover * carrier / ((1 + _uo + _lo) * (1 + _ui + _li))
    inward = cycle(rate=_scale * _uo * _li,
                   per_cycle=[move(1, urate_o, urate_i), move(1, lactate_i, lactate_o)], publish_extent=True)
    outward = cycle(rate=_scale * _ui * _lo,
                    per_cycle=[move(1, urate_i, urate_o), move(1, lactate_o, lactate_i)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_slc22a13", U)
external = cell.stock(cytosol, "urate_outside", U)
internal = cell.stock(cytosol, "urate", U)
route = UrateExchange(carrier=carrier, urate_o=external, urate_i=internal,
                      lactate_o=outside, lactate_i=lactate)
supply = synthesis(carrier, 0 * U / T, source="Optional apical OAT10 pulse only.")
loss = degradation(carrier, 0.1 / T, source="Assume MCT1 10 T surface lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U, external: 0 * U, internal: 0 * U}
