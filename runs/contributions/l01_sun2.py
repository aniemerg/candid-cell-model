"""Resolve lamina retention upstream of the SUN2-nesprin-2G cohort.

Q9UH99, PMID 19933576 supports lamin A interaction and SUN2
envelope localization. PMID 20724637 supports SUN2 and nesprin-2G
in fibroblast actin-linked nuclear lines. Model matched functional
sets at the envelope. Use peripheral lamin A contact sites distinct
from soluble nuclear LAP2alpha substrate. No subunit counts inferred.

Replace initially assembled cable sites with matched free sets.
Compare FHOD1 engagement at fixed SUN2 with different lamina supply.
Count one anchored set in each intermediate, free cable site and both
actin-bound states. Each completed site also retains a nesprin set.
Hepatocyte total half-lives are not fibroblast dissociation times.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_syne2 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LaminaRetention(Component):
    source = (
        "Assume lamin contact before KASH capture and reverse release "
        "only after actin disengagement. Borrow NuclearCable binding "
        "and release rates and 2/T allocation for both intermediates. "
        "Cytosol indexes envelope sites without moving lamins."
    )
    sun: Stock = reads_amount(U)
    lamin: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    nesprin: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    anchor_access = share(anchored, capacity=limit * anchored, grant=proportional)
    cable_access = share(site, capacity=limit * site, grant=proportional)
    capture = parameter(0.6 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    bind = cycle(rate=capture * sun * lamin, per_cycle=[move(1, sun, anchored), spend(1, lamin)])
    leave = cycle(rate=off * anchored, per_cycle=[move(1, anchored, sun), form(1, lamin)])
    couple = cycle(rate=capture * anchored * nesprin,
                   per_cycle=[move(1, anchored, site), spend(1, nesprin)], publish_extent=True)
    uncouple = cycle(rate=off * site, per_cycle=[move(1, site, anchored), form(1, nesprin)])


sun, lamin, anchored, nesprin = (
    cell.stock(cytosol, name, U) for name in (
        "available_sun2_cable_sets", "peripheral_lamin_a_contacts",
        "lamin_a_sun2_cable_sets", "available_syne2g_sets",
    )
)
parts: tuple[Component, ...] = (
    LaminaRetention(sun=sun, lamin=lamin, anchored=anchored, nesprin=nesprin, site=site),
)
start: dict[Stock, Quantity] = {sun: 0 * U, lamin: 0 * U, anchored: 0 * U, nesprin: 0 * U}
