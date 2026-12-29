"""R-HSA-2681681. PMID 7527058 reports interference with fibronectin
adhesion on mixed substrates containing mouse tenascin-C or -R.
Choose TNC and model the limiting case of mutual masking of one
accessible contact on each matrix protein. Steric exclusion of the
specific integrin pairs here is assumed, not measured specificity.

At fixed TNC vary TGM2-generated FN sites. Both alphaVbeta6 capture
on fibronectin and alphaVbeta3 capture on TNC draw from these same
free sites. Each masked pair contains one of each, neither receptor.
Borrow contact rates 1/(U T) and 0.5/T from l02_tenascin and permit
two free-site turnovers/T for association and receptor capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_tenascin import site
from runs.contributions.l12_avb6 import vacant
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TenascinMasking(Component):
    source = __doc__
    tnc: Stock = reads_amount(U)
    fn: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    tnc_access = share(tnc, capacity=limit * tnc, grant=proportional)
    fn_access = share(fn, capacity=limit * fn, grant=proportional)
    mask = cycle(rate=capture * tnc * fn,
                 per_cycle=[move(1, fn, masked), spend(1, tnc)], publish_extent=True)
    expose = cycle(rate=off * masked, per_cycle=[move(1, masked, fn), form(1, tnc)])


masked = cell.stock(cytosol, "matrix_tnc_fn1_masked", U)
route = TenascinMasking(tnc=site, fn=vacant, masked=masked)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {masked: 0 * U}
