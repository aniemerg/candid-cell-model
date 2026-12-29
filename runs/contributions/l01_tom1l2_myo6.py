"""PMIDs 23023224 and 28591580. Model the TOM1L2 contribution to
peripheral MYO6 endosome association with cortical actin. Assume GIPC
support is permissive. Use only a separately supplied nonciliary adaptor
cohort. The ciliary SSTR3 adaptor stays in its own compartment.

Compare GIPC1 cargo transfer and return of MYO6 vesicles at matched
internal input. Each tether contains one internal carrier, one adaptor
and one pre-existing filament unit. Assume static attachment during
residence with no processive motor travel.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_myosin import internal, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalTether(Component):
    source = (
        "Treat internalized MYO6 carriers as eligible before recycling. "
        "Lump adaptor and actin recruitment at GIPC1 capture scale "
        "1/(U^2 T), assume 2 T residence. No mapping of bulk hepatocyte "
        "MYO6 lifetime to endosomal dwell."
    )
    adaptor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    tether = cycle(rate=capture * carrier * adaptor * track,
                   per_cycle=[move(1, carrier, held), spend(1, adaptor), spend(1, track)],
                   publish_extent=True)
    detach = cycle(rate=off * held,
                   per_cycle=[move(1, held, carrier), form(1, adaptor), form(1, track)])


free = cell.stock(cytosol, "endosomal_tom1l2", U)
held = cell.stock(cytosol, "tom1l2_myo6_cortical_endosome", U)
parts: tuple[Component, ...] = (CorticalTether(adaptor=free, carrier=internal, track=filament, held=held),)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
