"""ER MINPP1 converts positional inositol phosphate isomers.

Q9UNW1, PMID 36589890. Continue from the 3-phosphate removal product. IP5 positional isomers lead to different pathways.
Each hydrolysis releases one Pi into the G6PT exchange pool. The
remaining phosphate count on each ring follows its position label.
All new products start empty. No cytosolic inositol import is assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_minpp1 import minpp1, pi
from runs.contributions.l10_minpp1 import ip5 as initial_ring
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalRingHydrolysis(Component):
    source = (
        "Assumed coefficients in 1/(U T), scaled from the dilute IP6 "
        "coefficient of l10_minpp1. Water and protons are buffered. "
        "Use the low-occupancy limit for the added substrates. "
        "Neglect feedback on earlier steps. The enzyme retains its "
        "existing supply and degradation in l06_minpp1."
    )
    enzyme: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ip12456: Stock = reads_amount(U)
    ip1256: Stock = reads_amount(U)
    ip126: Stock = reads_amount(U)
    ip12: Stock = reads_amount(U)
    ip2: Stock = reads_amount(U)
    _available = enzyme
    # RHEA:77115
    k1 = parameter(1 / (U * T), nonnegative=True)
    step1 = cycle(
        rate=k1 * _available * ip12456,
        per_cycle=[move(1, ip12456, ip1256), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77119
    k2 = parameter(0.5 / (U * T), nonnegative=True)
    step2 = cycle(
        rate=k2 * _available * ip1256,
        per_cycle=[move(1, ip1256, ip126), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77131
    k3 = parameter(0.25 / (U * T), nonnegative=True)
    step3 = cycle(
        rate=k3 * _available * ip126,
        per_cycle=[move(1, ip126, ip12), form(1, phosphate)],
        publish_extent=True,
    )
    # RHEA:77135
    k4 = parameter(0.1 / (U * T), nonnegative=True)
    step4 = cycle(
        rate=k4 * _available * ip12,
        per_cycle=[move(1, ip12, ip2), form(1, phosphate)],
        publish_extent=True,
    )


ip1256 = cell.stock(cytosol, "er_ins_1256_p4", U)
ip126 = cell.stock(cytosol, "er_ins_126_p3", U)
ip12 = cell.stock(cytosol, "er_ins_12_p2", U)
ip2 = cell.stock(cytosol, "er_ins_2_p1", U)
route = LuminalRingHydrolysis(
    enzyme=minpp1, phosphate=pi, ip12456=initial_ring,
    ip1256=ip1256, ip126=ip126, ip12=ip12, ip2=ip2,
).named("met_minpp1_12456")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ip1256, ip126, ip12, ip2)}
