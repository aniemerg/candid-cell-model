"""Q5T7B8 and PMID 30375385. KIF24 recruits MPP9 before
CEP97:CP110 loading at the mother centriole. Supply mobile MPP9
in place of the competent l12_cep97 pulse. Interpret its pooled
localization step as final ring capture here. At equal KIF24
compare transient loss of shortening capacity and CEP290 availability
with variable adaptor. Each encounter holds one MPP9 and one motor.
The marked encounter also retains the NEK2 phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_kif24 import basal, marked
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep97 import mpp9
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mpp9Placement(Component):
    source = (
        "Assume transient occupancy blocks shortening and protects "
        "KIF24 from turnover. No phosphorylation preference assigned. "
        "Borrow 1/(U T) capture and 0.5/T escape from distal interactions. "
        "Set handoff to 1/T, with motor released before pair loading."
    )
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * motor * adaptor,
                 per_cycle=[move(1, adaptor, held), spend(1, motor)])
    detach = cycle(rate=escape * held, per_cycle=[move(1, held, adaptor), form(1, motor)])
    place = cycle(rate=delivery * held, per_cycle=[move(1, held, local), form(1, motor)],
                  publish_extent=True)


mobile, held, phospho = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("mobile_mpp9", "kif24_mpp9", "nek2_marked_kif24_mpp9")
)
parts: tuple[Component, ...] = (
    Mpp9Placement(motor=basal, adaptor=mobile, held=held, local=mpp9).named("basal_mpp9"),
    Mpp9Placement(motor=marked, adaptor=mobile, held=phospho, local=mpp9).named("marked_mpp9"),
    *(Access(pool=s).named(f"mpp9_placement_access_{i}")
      for i, s in enumerate((mobile, marked, held, phospho))),
    synthesis(mobile, 0 * U / T, source="Optional uncaptured MPP9 input."),
    degradation(mobile, 0.05 / T, source="Match KIF24 lifetime for free adaptor only."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
