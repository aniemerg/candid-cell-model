"""ER MINPP1 converts positional inositol phosphate isomers.

Q9UNW1, PMID 36589890. The alternative 4-phosphate removal from IP6 competes with 3-phosphate removal. Keep the 12356 series separate from 12456.
Each hydrolysis releases one Pi into the G6PT exchange pool. The
remaining phosphate count on each ring follows its position label.
All new products start empty. No cytosolic inositol import is assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_minpp1 import minpp1, pi
from runs.contributions.l10_minpp1 import ip6 as initial_ring
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalRingHydrolysis(Component):
    source = (
        "Assumed coefficients in 1/(U T), scaled from the dilute IP6 "
        "coefficient of l10_minpp1. Water and protons are buffered. "
        "Added substrates compete with assumed common 1 U affinity. "
        "Neglect feedback on earlier steps. The enzyme retains its "
        "existing supply and degradation in l06_minpp1."
    )
    enzyme: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ip6: Stock = reads_amount(U)
    ip12356: Stock = reads_amount(U)
    ip1236: Stock = reads_amount(U)
    ip123: Stock = reads_amount(U)
    _available = enzyme / (1 + (ip6 + ip12356 + ip1236) / (1 * U))
    # RHEA:20960
    k1 = parameter(1 / (U * T), nonnegative=True)
    step1 = cycle(
        rate=k1 * _available * ip6,
        per_cycle=[move(1, ip6, ip12356), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77111
    k2 = parameter(0.5 / (U * T), nonnegative=True)
    step2 = cycle(
        rate=k2 * _available * ip12356,
        per_cycle=[move(1, ip12356, ip1236), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77123
    k3 = parameter(0.25 / (U * T), nonnegative=True)
    step3 = cycle(
        rate=k3 * _available * ip1236,
        per_cycle=[move(1, ip1236, ip123), form(1, phosphate)],
        publish_extent=True,
    )


ip12356 = cell.stock(cytosol, "er_ins_12356_p5", U)
ip1236 = cell.stock(cytosol, "er_ins_1236_p4", U)
ip123 = cell.stock(cytosol, "er_ins_123_p3", U)
route = LuminalRingHydrolysis(
    enzyme=minpp1, phosphate=pi, ip6=initial_ring,
    ip12356=ip12356, ip1236=ip1236, ip123=ip123,
).named("met_minpp1_12356")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ip12356, ip1236, ip123)}
