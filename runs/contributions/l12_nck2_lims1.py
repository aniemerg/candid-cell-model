"""PMID 15721255 reports an isolated NCK2 SH3:PINCH1 LIM4
Kd around 3 mM and an effect on morphology. Resolve a transient
contact only in concentrated focal adhesions. Assume the domain
is exposed on assembled ILK:PINCH1:PARVA bridges. Do not transfer
the isolated domain Kd to a cell concentration.

Compare WIRE recruitment at matched NCK2 as bridge supply changes.
Each contact retains one NCK2, the intact scaffold, MgATP and two
ACTB units. Preserve the original bridge release hazard, returning
the adaptor immediately on loss of the bridge.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nck2 import free
from runs.contributions.l12_rsu1 import bridged, loaded, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransientPinch(Component):
    source = (
        "Assume 0.02/(U T) encounter and 1/T escape for low "
        "occupancy beside 0.25/T scaffold release from l01_ipp. "
        "Assume no simultaneous recruitment to other locations."
    )
    adaptor: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    capture = parameter(0.02 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=capture * bridge * adaptor,
                 per_cycle=[move(1, bridge, held), spend(1, adaptor)], publish_extent=True)
    leave = cycle(rate=escape * held, per_cycle=[move(1, held, bridge), form(1, adaptor)])
    unbundle = cycle(rate=release * held,
                     per_cycle=[move(1, held, scaffold), form(1, adaptor), form(2, polymer)])


held = cell.stock(cytosol, "nck2_mgatp_ilk_lims1_parva_two_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=bridged).named("pinch1_bridge_access"),
    Access(pool=held).named("pinch1_nck2_access"),
    TransientPinch(adaptor=free, bridge=bridged, held=held, scaffold=loaded, polymer=filament),
)
start: dict[Stock, Quantity] = {held: 0 * U}
