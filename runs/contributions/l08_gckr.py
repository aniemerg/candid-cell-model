"""Reactome R-HSA-170796. GKRP-dependent import (PMID 10601273).
Human GKRP structural studies (PMIDs 23621087, 23957911) support F6P
promotion and F1P opposition of inhibition. Assume rapid equilibrium
with both cytosolic sugar phosphate pools and negligible sequestration.

Pulse GKRP with active hepatic glucokinase. KHK product favors release,
whereas GPI-derived F6P favors retention. Only free cytosolic GCK
in l08_gck phosphorylates glucose. The complex is inactive in transit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_gck import active, released
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions.l10_aldob import f1p
from runs.contributions.l10_fbp2 import f6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class HepaticRetention(Component):
    source = (
        "Assume 1 U effector midpoints, equal basal weights for capture "
        "and release and a twofold maximal bias relative to basal. Use "
        "1 T pore transit in either direction at unit pore abundance. "
        "Pool GKRP return after dissociation into a separate export step."
    )
    gck: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(gck, capacity=limit * gck, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    _total = one + six + 1 * U
    _capture = (six + 0.5 * U) / _total
    _release = (one + 0.5 * U) / _total
    bind = cycle(rate=binding * regulator * gck * _capture,
                 per_cycle=[move(1, gck, pair), spend(1, regulator)])
    enter = flow(source=pair, target=stored, rate=transit * pair * (pore + primed), publish_total=True)
    free = cycle(rate=release * stored * _release,
                 per_cycle=[move(1, stored, available), form(1, empty)], publish_extent=True)
    recycle = flow(source=empty, target=regulator, rate=transit * empty * (pore + primed))


regulator = cell.stock(cytosol, "free_gckr", U)
pair = cell.stock(cytosol, "gck1_gckr", U)
stored = cell.stock(nucleus, "retained_gck1_gckr", U)
empty = cell.stock(nucleus, "free_nuclear_gckr", U)
route = HepaticRetention(gck=active, regulator=regulator, pair=pair, stored=stored, empty=empty,
                         available=released, one=f1p, six=f6p, pore=resident, primed=primed)
parts: tuple[Component, ...] = (route,)
# Closed regulator cohort. Both pair and stored count one GCK and one GKRP.
start: dict[Stock, Quantity] = {regulator: 0 * U, pair: 0 * U, stored: 0 * U, empty: 0 * U}
