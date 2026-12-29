"""Conditional interphase stress fibers. Vary cyclin A2 at fixed
CDK1 and cyclin B1. Count CDK1 in each complex and free, FMNL2
across three states and one filament equivalent per protected unit.
Follow filament available for FHOD1. No peripheral adhesion response.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l06_ireb2 import cdk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InterphaseFormin(Component):
    source = (
        "PMID 29930204, S-phase adhesion maintenance and FMNL2 S1016. "
        "Use cyclin A2-CDK1 for interphase transfer. Assume cyclin B1 "
        "competes for a finite CDK1 pool. Omit changes in activation of "
        "the competing complex. Match l06_ireb2 unit encounter, release "
        "and transfer scales. Assume 2 T free reset with buffered "
        "phosphatase and borrow l12_fhod1 bundling and protection rates."
    )
    cyclin: Stock = reads_amount(U)
    cdk: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    bundled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    bind = parameter(0.6 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(marked, capacity=limit * marked, grant=proportional)
    # One policy for available cyclin A2, spent by this pairing, by the
    # resolved nuclear pairing (l06_ccna2_cdk1), by ER retention
    # (l06_scaper) and by the CDK2 and degradation routes.
    cyclin_access = share(cyclin, capacity=limit * cyclin, grant=proportional)
    pair = cycle(rate=capture * cyclin * cdk, per_cycle=[move(1, cdk, enzyme), spend(1, cyclin)])
    split = cycle(rate=release * enzyme, per_cycle=[move(1, enzyme, cdk), form(1, cyclin)])
    prime = cycle(rate=transfer * enzyme * plain * atp,
                  per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, plain), form(1, pi)])
    protect = cycle(rate=bind * tracks * marked, per_cycle=[spend(1, tracks), move(1, marked, bundled)])
    detach = cycle(rate=off * bundled, per_cycle=[form(1, tracks), move(1, bundled, marked)])


cyclin, enzyme, plain, marked, bundled = (
    cell.stock(cytosol, name, U) for name in (
        "available_ccna2", "active_ccna2_cdk1", "free_fmnl2", "fmnl2_ps1016", "fmnl2_protected_actb",
    )
)
parts: tuple[Component, ...] = (
    InterphaseFormin(cyclin=cyclin, cdk=cdk, enzyme=enzyme, plain=plain, marked=marked,
                     tracks=filament, bundled=bundled, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cyclin, enzyme, plain, marked, bundled)}
