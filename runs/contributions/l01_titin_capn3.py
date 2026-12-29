"""Titin-associated CAPN3 supplies mobile protease after a calcium pulse.

Compare AHNAK cleavage and dysferlin occupancy when an equal CAPN3 input
starts on titin or mobile. Count protease in the anchored and mobile
states and existing turnover. Each departure exposes one titin site.
Do not charge ATP for candidate titin phosphorylation: PMID 24850911
reports a catalytically inactive kinase domain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_capn3 import capn3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SarcomereRelease(Component):
    source = (
        "Q8WZ42, PMID 9642272 titin association and PMID 37298357 "
        "calcium-dependent CAPN3 autolysis and release. Assume one "
        "protease equivalent per occupied sarcomeric binding site, "
        "inaccessible to membrane AHNAK until release. Lump activating "
        "cleavages into departure and let mobile activity decay via "
        "l09_capn3. Assume a 1 T release time at unit calcium using "
        "that module's low-calcium response and no reloading."
    )
    anchored: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    depart = cycle(
        rate=activity * anchored * signal,
        per_cycle=[spend(1, anchored), form(1, site), form(1, mobile)], publish_extent=True,
    )


anchored = cell.stock(cytosol, "titin_bound_capn3", U)
vacant = cell.stock(cytosol, "vacated_titin_capn3_sites", U)
route = SarcomereRelease(anchored=anchored, signal=calcium, site=vacant, mobile=capn3)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {anchored: 0 * U, vacant: 0 * U}
