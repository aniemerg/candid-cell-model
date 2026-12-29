"""MAR03007. PMID 12739169 suggests a liver peroxisomal MCT1
fraction. Keep this localization conditional in humans. No
conversion of whole hepatocyte MCT1 copies to peroxisomal sites.
Use the l08_perox_mct2 convention for ancillary protein access.

Compare LDHBx NAD regeneration at equal active MCT1 versus MCT2
with dilute cytosolic pyruvate. Each crossing moves one acid
equivalent per lactate or pyruvate. LDHBx interconverts C3 pools
without affecting the total count across the two compartments.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_perox_mct2 import (
    acid, h_in, lactate, local, peroxisome, product, pyruvate,
)
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalMctOne(Component):
    source = (
        "PMC2270204 comparative oocyte MCT1 midpoints 3.5 mM L-lactate "
        "and 1 mM pyruvate as proxies at 1 mM/U. Match MCT2 symmetric "
        "occupancy with 1 U proton scales, three resting weights at unit "
        "acid on both faces and 2/T saturated turnover."
    )
    carrier: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    kp = parameter(1 * U, within=(0.001, 1000))
    kl = parameter(3.5 * U, within=(0.001, 1000))
    _in = 3 * hi * (li / kl + pi / kp)
    _out = 3 * ho * (lo / kl + po / kp)
    _rate = turnover * carrier * 3 / (1 * U + hi + ho + _in + _out)
    uptake = cycle(rate=_rate * ho * po / kp,
                   per_cycle=[move(1, ho, hi), move(1, po, pi)], publish_extent=True)
    release = cycle(rate=_rate * hi * pi / kp,
                    per_cycle=[move(1, hi, ho), move(1, pi, po)], publish_extent=True)
    import_lactate = cycle(rate=_rate * ho * lo / kl,
                           per_cycle=[move(1, ho, hi), move(1, lo, li)], publish_extent=True)
    export_lactate = cycle(rate=_rate * hi * li / kl,
                           per_cycle=[move(1, hi, ho), move(1, li, lo)], publish_extent=True)


carrier = cell.stock(peroxisome, "active_mct1", U)
route = PeroxisomalMctOne(carrier=carrier, hi=acid, ho=h_in, li=product, lo=lactate,
                          pi=local, po=pyruvate)
parts: tuple[Component, ...] = (
    route, Access(pool=product).named("peroxisomal_lactate_access"),
    synthesis(carrier, 0 * U / T, source="Optional prelocalized MCT1 pulse."),
    degradation(carrier, 0.05 / T, source="Match 20 T MCT2 residence, no hours to T mapping."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
