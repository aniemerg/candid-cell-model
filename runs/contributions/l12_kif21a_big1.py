"""PMID 19020088, altered perinuclear BIG1 distribution after
loss of KIF21A. Model local presentation to ARL1 as a hypothesis.
Do not infer directed inward kinesin movement or transfer KANK1
migration phenotypes to KIF21A (PMID 22084092).

At fixed BIG1 compare Golgi ARF1 exchange and cortical MYO9B
occlusion across KIF21A inputs. One encounter removes one motor
from cortical pausing and one BIG1 from other routes. Return both
on escape or only motor upon productive docking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif21a import motor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_big1 import free, local, docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LocalPresentation(Component):
    source = (
        "Borrow BIG1 binding 1/(U T), 2 T residence and assume "
        "twofold greater local encounter with ARL1. Resolve "
        "association alone without an added motor step."
    )
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    arl: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    present = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=on * motor * cargo, per_cycle=[move(1, cargo, held), spend(1, motor)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, cargo), form(1, motor)])
    dock = cycle(rate=present * held * arl,
                 per_cycle=[move(1, held, arrived), spend(1, arl), form(1, motor)], publish_extent=True)


held = cell.stock(cytosol, "perinuclear_kif21a_big1", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("kif21a_big1_access"),
    LocalPresentation(motor=motor, cargo=free, held=held, arl=local, arrived=docked),
)
start: dict[Stock, Quantity] = {held: 0 * U}
