"""Conditional melanocyte with exon-F-positive MYO5A. Compare peripheral
pigment cargo and RAB11B recycling at matched VAMP7 delivery and varying
MLPH. Follow delivered cargo as a tracer of intact organelles. Count one
Rab27A-GTP and adaptor per engaged or moving unit, one motor in transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l08_bloc3 import delivered, melanosome
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab11b import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PigmentCapture(Component):
    source = (
        "Q9BV36, doi:10.1038/ncb760, Rab27A and melanophilin recruit "
        "exon-F myosin Va. Assume one receptor unit per cargo-positive "
        "organelle equivalent, rapid recycling after peripheral delivery, "
        "no Rab hydrolysis over this pulse. Borrow MYO5A 1 T encounters "
        "at unit inputs and 2 T escape. Assume one effective ATP step "
        "per capture at unit tracks and ATP, without a distance estimate."
    )
    cargo: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(engaged, capacity=limit * engaged, grant=proportional)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = parameter(1 / (U * T), nonnegative=True)
    travel = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=encounter * cargo * rab * adaptor,
                    per_cycle=[move(1, cargo, engaged), spend(1, rab), spend(1, adaptor)])
    abort = cycle(rate=off * engaged,
                  per_cycle=[move(1, engaged, cargo), form(1, rab), form(1, adaptor)])
    load = cycle(rate=dock * engaged * motor, per_cycle=[move(1, engaged, moving), spend(1, motor)])
    arrive = cycle(rate=travel * tracks * moving * atp,
                   per_cycle=[move(1, moving, peripheral), form(1, motor), form(1, adaptor),
                              form(1, rab), move(1, atp, adp), form(1, pi)], publish_extent=True)


adaptor = cell.stock(cytosol, "available_mlph", U)
rab, engaged, moving, peripheral = (
    cell.stock(melanosome, name, U) for name in (
        "available_rab27a_gtp", "cargo_rab27a_mlph", "myo5a_mlph_cargo", "peripheral_pigment_cargo",
    )
)
parts: tuple[Component, ...] = (
    PigmentCapture(cargo=delivered, rab=rab, adaptor=adaptor, engaged=engaged, motor=free,
                   moving=moving, tracks=filament, peripheral=peripheral, atp=atp_c, adp=adp_c,
                   pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, rab, engaged, moving, peripheral)}
