"""Bipolar Eg5 capture and sliding on existing spindle polymer.

P52732. PMID 15875026 observed tetrameric Eg5 moving on both
antiparallel microtubules at about 20 nm/s per side in vitro. Count
paired advances only, with an assumed ATP per side and buffered
water. No conversion from T to speed or prediction of spindle length.
As for Kid, select a mitotic polymer pulse. Assume compatible opposing
geometry on second capture, one dimer footprint per side.

At matched Kid compare stable spindle binding and ATP use with varying
available Eg5. Add one lattice dimer per single and two per bridge to
the polymer balance. All three motor states count as four subunits.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SpindleSlide(Component):
    source = (
        "Assume Kid-like 1/(U T) capture and 2 T residence on each side. "
        "Only bridged tetramers slide. Assume 1 paired step/T at 1 U "
        "ATP, saturating at 2/T, with independent detachment."
    )
    motor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    attach = cycle(rate=bind * motor * track, per_cycle=[move(1, motor, single), spend(1, track)])
    detach = cycle(rate=off * single, per_cycle=[move(1, single, motor), form(1, track)])
    crosslink = cycle(rate=bind * single * track, per_cycle=[move(1, single, bridge), spend(1, track)])
    uncouple = cycle(rate=off * bridge, per_cycle=[move(1, bridge, single), form(1, track)])
    advance = cycle(rate=turnover * bridge * atp / (1 * U + atp),
                    per_cycle=[move(2, atp, adp), form(2, pi)], publish_extent=True)


free, single, bridge = (cell.stock(cytosol, name, U) for name in
                        ("kif11_mitotic_tetramer", "kif11_single_track", "kif11_spindle_bridge"))
parts: tuple[Component, ...] = (
    Access(pool=free).named("kif11_motor_access"),
    Access(pool=single).named("kif11_track_access"),
    synthesis(free, 0 * U / T, source="Optional input of preassembled mitotic tetramers."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime beyond short sliding window."),
    SpindleSlide(motor=free, track=polymer, single=single, bridge=bridge,
                 atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, single: 0 * U, bridge: 0 * U}
