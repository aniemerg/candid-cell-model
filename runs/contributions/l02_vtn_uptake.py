"""R-HSA-2426471. Use alphaVbeta5 as established in human skin
fibroblasts (PMIDs 7685013, 9443892). The event label's alpha3beta5
does not match these studies. Resolve uptake of an accessible matrix
cohort competing with alphaVbeta3 and PAI-1. Deposited collagen stays
in the matrix. Track cargo to internal delivery before degradation.

Assume 1/(U T) receptor binding and coat recruitment, 2 T surface
residence without uptake and 1 T uncoating. The reported vesicular
colocalization within five minutes does not calibrate T. One shared
clathrin capacity per occupied pit. Keep receptor in endosomes over
this window. Count it in free, bound, coated and internal states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_vtn import vtn
from runs.contributions.l08_ap1b import lattice
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VitronectinUptake(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    uncoat = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=limit * bound, grant=proportional)
    bind = cycle(rate=capture * receptor * site,
                 per_cycle=[move(1, receptor, bound), spend(1, site)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, receptor), form(1, site)])
    commit = cycle(rate=recruitment * bound * coat,
                   per_cycle=[move(1, bound, pit), spend(1, coat)], publish_extent=True)
    deliver = cycle(rate=uncoat * pit,
                    per_cycle=[move(1, pit, internal), form(1, coat), form(1, cargo)], publish_extent=True)


receptor, bound, pit, internal, cargo = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "surface_itgav_itgb5", "avb5_vtn", "coated_avb5_vtn", "endosomal_avb5", "endosomal_vtn",
    )
)
route = VitronectinUptake(receptor=receptor, site=vtn, bound=bound, coat=lattice,
                          pit=pit, internal=internal, cargo=cargo)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
