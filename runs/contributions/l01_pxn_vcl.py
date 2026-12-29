"""Compare vinculin protection of alpha-catenin and filament access
as intact paxillin varies. Count free and actin-bound PXN:VCL in both
protein balances. Count only tethered in the ACTB balance. Assume a
mobile VCL pulse shared across cortical and matrix adhesion sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_parva_pxn import pxn
from runs.contributions.l01_vcl import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VinculinBridge(Component):
    source = (
        "PMID 40259376, paxillin LD2 binding to vinculin tail compatible "
        "with actin binding. Assume one open VCL per full-length PXN "
        "and sequential reversible capture of one filament unit. Model "
        "alternative localization to alpha-catenin as spatial exclusion. "
        "No FAK activation inferred. Borrow PARVA-PXN contact scales "
        "and 2 T actin dwell with 2/T access for competing requests."
    )
    pxn: Stock = reads_amount(U)
    vcl: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(vcl, capacity=ceiling * vcl, grant=proportional)
    allocation = share(pair, capacity=ceiling * pair, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=bind * pxn * vcl, per_cycle=[move(1, pxn, pair), spend(1, vcl)])
    split = cycle(rate=off * pair, per_cycle=[move(1, pair, pxn), form(1, vcl)])
    attach = cycle(rate=capture * actin * pair, per_cycle=[move(1, pair, tether), spend(1, actin)],
                   publish_extent=True)
    detach = cycle(rate=release * tether, per_cycle=[move(1, tether, pair), form(1, actin)])


pair = cell.stock(cytosol, "pxn_ld2_vcl", U)
tether = cell.stock(cytosol, "pxn_ld2_vcl_actb", U)
parts: tuple[Component, ...] = (
    VinculinBridge(pxn=pxn, vcl=free, pair=pair, actin=filament, tether=tether),
)
start: dict[Stock, Quantity] = {pair: 0 * U, tether: 0 * U}
