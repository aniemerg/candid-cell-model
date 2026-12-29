"""Mitotic branch of the shared KMN cohort.

A bridged unit still contains its engaged site and KNL1 complex. Count it
once with l01_knl.attached for total KMN engagement. Free CKAP5 + bridged
and ready scaffold + bridged are separately conserved. Compare equal site
inputs with and without free CKAP5 to follow repeat dynactin loading.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l01_knl import attached, sites, knl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FiberProtection(Component):
    source = (
        "R03 CPX-26706 Description and Complex properties, all three (0) "
        "multiplicities unresolved. Booth et al. PMC3049211 Figs 6-7, "
        "mitotic cell EM links clathrin to short inter-microtubule bridges "
        "and fiber integrity. Model one effective CKAP5 and one ready "
        "CLTA/CLTC-TACC3 equivalent per protected attachment neighborhood. "
        "No inference of molecular stoichiometry from bridge length. "
        "Assume protection lasts until bridge release and only exposed "
        "failures reset the site to the corona loading pathway. This pools "
        "microtubule loss and renewed capture competence, omitting geometry."
    )
    bare: Stock = reads_amount(U)
    ckap5: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    # Synthetic: capture comparable to KMN engagement at unit supplies,
    # release and failure on a slower 2 T scale. Allow either fate access.
    association = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    failure = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bare, capacity=limit * bare, grant=proportional)
    bridge = cycle(
        rate=association * bare * ckap5 * scaffold,
        per_cycle=[spend(1, bare), spend(1, ckap5), spend(1, scaffold), form(1, linked)],
    )
    unbridge = cycle(
        rate=escape * linked,
        per_cycle=[spend(1, linked), form(1, bare), form(1, ckap5), form(1, scaffold)],
    )
    lose = cycle(
        rate=failure * bare,
        per_cycle=[spend(1, bare), form(1, reset), form(1, returned)], publish_extent=True,
    )


ckap5 = cell.stock(cytosol, "ckap5_available", U)
scaffold = cell.stock(cytosol, "clta_cltc_tacc3_ready", U)
linked = cell.stock(cytosol, "kmn_cpx26706_bridged", U)
protection = FiberProtection(
    bare=attached, ckap5=ckap5, scaffold=scaffold, linked=linked, reset=sites, returned=knl,
)
parts: tuple[Component, ...] = (protection,)
# Assumed mobilizable pools. No pre-engaged sites in the default cell.
start: dict[Stock, Quantity] = {ckap5: 1 * U, scaffold: 1 * U, linked: 0 * U}
