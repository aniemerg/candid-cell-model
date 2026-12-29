"""Q96QZ7. PMC8115569 localizes MAGI1 to mature endothelial
adhesions and reports co-precipitation with talin-1 and beta3.
Assume access to the shared tenascin-ligated alphaVbeta3:TLN1 cohort.
This represents localization, without asserting direct binding to
tenascin or requirement of this particular ligand. The spatially
separate JAM4 cohort competes for the same mobile scaffold.

Vary tenascin occupancy and follow JAM4 available to LNX1. Count
each retained unit with matrix sites, receptor, talin and MAGI1.
Assume MAGI1 release precedes contact turnover. No hepatocyte
lifetime mapping or total protein loss in this redistribution pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_igsf5 import free
from runs.contributions.l02_tenascin import adhesion
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FocalScaffold(Component):
    source = __doc__
    mobile: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    # Borrow tenascin contact access and exchange times.
    limit = parameter(3 / T, nonnegative=True)
    scaffold_access = share(mobile, capacity=limit * mobile, grant=proportional)
    site_access = share(mature, capacity=limit * mature, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * mobile * mature, publish_extent=True,
                    per_cycle=[move(1, mature, associated), spend(1, mobile)])
    release = cycle(rate=off * associated, per_cycle=[move(1, associated, mature), form(1, mobile)])


associated = cell.stock(cytosol, "magi1_tnc_itgav_itgb3_talin1", U)
parts: tuple[Component, ...] = (
    FocalScaffold(mobile=free, mature=adhesion, associated=associated),
)
start: dict[Stock, Quantity] = {associated: 0 * U}
