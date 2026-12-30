"""METTL22 and a finite nuclear KIN17 methylation window.

Q9BUU2 RHEA:54192 PMID 23349634 supports KIN17 K135 trimethylation.
PMID 24140279 reports redistribution upon METTL22 overexpression,
insufficient to set physiological export rates or a spliceosome gate.
Resolve one newly available cohort before joining the existing KIN17
marker pool. All methyl states leave this window equally and do not
re-enter after marker recycling.

Move 0.5 U of free KIN17 into bare and compare 0 and 1 U METTL22.
Follow nuclear SAM competition with KMT2A and marked KIN17 delivery.
Sum the four intermediates, free KIN17 and pre_act for marker balance.
Cumulative transfer equals the weighted methyl counts still present
plus those delivered, and equals SAH production on this route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l04_early_activation import kin17
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class KinMethylation(Component):
    source = (
        "Assume three distributive steps with equal 1 U half-scales, "
        "shared 0.5/T turnover borrowed from PRDM7 and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capacity = parameter(0.5 / T, nonnegative=True)
    _scale = capacity * enzyme * donor / (1 * U + donor) / (1 * U + zero + mono + di)
    first = cycle(rate=_scale * zero, per_cycle=[move(1, zero, mono), move(1, donor, spent)],
                  publish_extent=True)
    second = cycle(rate=_scale * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)],
                   publish_extent=True)
    third = cycle(rate=_scale * di, per_cycle=[move(1, di, tri), move(1, donor, spent)],
                  publish_extent=True)


class KinDelivery(Component):
    source = "Assume 1 T mean window, borrowing the early activation exchange timescale."
    precursor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    deliver = flow(source=precursor, target=free, rate=release * precursor, publish_total=True)


active = cell.stock(nucleus, "active_mettl22", U)
states = tuple(cell.stock(nucleus, f"kin17_k135_me{i}", U) for i in range(4))
bare, mono, di, tri = states
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, *states)}
parts: tuple[Component, ...] = (
    KinMethylation(enzyme=active, zero=bare, mono=mono, di=di, tri=tri, donor=sam, spent=sah),
    *(KinDelivery(precursor=s, free=kin17).named(f"kin17_delivery_{i}") for i, s in enumerate(states)),
    *(RemodelerAccess(pool=s).named(f"kin17_access_{i}") for i, s in enumerate(states[:3])),
    pt.synthesis(active, 0 * U / T, source="Optional METTL22 nuclear pulse."),
    pt.degradation(active, 0.05 / T, source="Borrow 20 T effective KMT2A lifetime."),
)


# METTL22 (UniProt Q9BUU2, RHEA:54192) supplies the nucleus pool read by KinMethylation.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "METTL22", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
