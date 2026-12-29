"""A pulse of sorting-competent ZnT2 can draw on existing lysosomal acid.

Supply a precursor pulse with free AP-3 complexes. Their delta subunits
are AP3D1. Follow free + coated sites and the sum of precursor, coated,
delivered and retired transporter. Add the new exchange extent to the
other ZnT routes when accounting for zinc and proton displacement.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l08_zinc as z
from runs.expression_inventory import cytosol
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Ap3Sorting(Component):
    source = (
        "R03 O14617 rows 21686 (IEA), 21699 (NAS), 21708 (IMP). "
        "PMID 25808614, mammary epithelial cell imaging and lysosomal "
        "zinc support AP-3-dependent ZnT2 redistribution. Assume one "
        "reusable AP3D1-containing coat site per accessible carrier unit. "
        "Pool budding, uncoating and arrival. Adopt the AP-5-like order "
        "of magnitude of one T for transit and unit-site loading. Allow "
        "two precursor pool equivalents per T before proportional sharing."
    )
    sites: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    coat = cycle(
        rate=capture * sites * precursor,
        per_cycle=[spend(1, sites), spend(1, precursor), form(1, occupied)],
    )
    arrive = cycle(
        rate=transit * occupied,
        per_cycle=[spend(1, occupied), form(1, sites), form(1, delivered)],
        publish_extent=True,
    )


sites = cell.stock(cytosol, "free_endosomal_ap3", U)
precursor = cell.stock(cytosol, "endosomal_znt2", U)
occupied = cell.stock(cytosol, "ap3_occupied_znt2", U)
delivered = cell.stock(z.lysosome, "active_znt2", U)
sorting = Ap3Sorting(sites=sites, precursor=precursor, occupied=occupied, delivered=delivered)
# Use the same illustrative low-load kinetics and 2 H+ per Zn2+ as
# l08_zinc. The shared ion allocations are defined by l11_znt4.
transport = z.ZincAntiport(
    carrier=delivered, mobile=z.mobile, stored=z.stored, acid=z.acid, displaced=z.displaced,
).named("lysosomal_znt2")
supply = synthesis(precursor, 0 * U / T, source="No ongoing supply in the pulse.")
early_loss = degradation(precursor, 0.1 / T, source="Assume 10 T lifetime before coat capture.")
late_loss = degradation(delivered, 0.1 / T, source="Borrow lysosomal ZnT lifetime from l08_zinc.")
# Delivered ZnT2 is now drawn by its own loss and by heterodimer pairing in
# l09b_znt2_znt10, so its one shared policy belongs here with the declaration.
access = Access(pool=delivered).named("l09b_active_znt2_access")
parts: tuple[Component, ...] = (sorting, transport, supply, early_loss, late_loss, access)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, precursor, occupied, delivered)}
