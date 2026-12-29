"""P18577. Human red cell cryo-EM PMID 35835865 resolves
one RhCE attached to ankyrin with two RhAG. Select the six-band-3
class of l01_epb42. Assume a supplementary cohort of undelivered
RhAG chains requiring RhCE and rapid surface arrival together.
Keep the pre-existing l08_rhag surface cohort intact. Only RhAG
contributes ammonia permeability. Omit methylamine in this pulse.

Vary RhCE at fixed precursor RhAG and measure bath nitrogen
redistribution and mobile band 3 recovery. Both trimer states
hold two RhAG and one RhCE. Attached also holds one ANK1,
one EPB42 and six band 3. Closed erythroid redistribution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_epb42 import full
from runs.contributions.l02_rhag_nitrogen import ErythroidAmmonia, ammonium, bath
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RhAssembly(Component):
    source = (
        "Assume one unit-input encounter per T using RhAG pair "
        "equivalents, stable assembly and rapid membrane delivery. "
        "Borrow EPB42 unit docking and 5 T residence."
    )
    ce: Stock = reads_amount(U)
    ag: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    assemble = cycle(rate=k * ce * (ag / 2), per_cycle=[move(1, ce, trimer), spend(2, ag)])
    bind = cycle(rate=k * trimer * scaffold, per_cycle=[move(1, trimer, attached), spend(1, scaffold)])
    detach = cycle(rate=release * attached, per_cycle=[move(1, attached, trimer), form(1, scaffold)])


class RhTrimerTransport(ErythroidAmmonia):
    source = (
        "Match l02_rhag_nitrogen equal volumes, fixed pH and 1 U "
        "combined midpoint. Assume equal activity per RhAG before "
        "and after ankyrin attachment, two active pores per trimer."
    )
    anchored: Stock = reads_amount(U)
    _capacity = (2 * ErythroidAmmonia.turnover * (ErythroidAmmonia.pore + anchored)
                 / (ErythroidAmmonia.half + ErythroidAmmonia.inside + ErythroidAmmonia.outside))
    exit_cell = flow(source=ErythroidAmmonia.inside, target=ErythroidAmmonia.outside,
                     rate=_capacity * ErythroidAmmonia.inside, publish_total=True)
    enter = flow(source=ErythroidAmmonia.outside, target=ErythroidAmmonia.inside,
                 rate=_capacity * ErythroidAmmonia.outside, publish_total=True)


ce, ag, trimer, attached = (cell.stock(cytosol, name, U) for name in (
    "available_rhce", "undelivered_rhag", "surface_rhce_rhag2", "ank1_epb42_band3_6_rh_trimer",
))
parts: tuple[Component, ...] = (
    RhAssembly(ce=ce, ag=ag, trimer=trimer, scaffold=full, attached=attached),
    RhTrimerTransport(pore=trimer, anchored=attached, inside=ammonium, outside=bath),
    Access(pool=full).named("ank1_epb42_full_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ce, ag, trimer, attached)}
