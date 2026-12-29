"""R-HSA-2466238 cites Vynios et al. 2001 and Douglas et al.
2008, porcine/bovine binding observations. Borrow for accessible
human type II and N-processed III. Use the existing substrate limits
for free trimers. Test a short interval in which associated trimers
leave the alignment and cleavage pools. No protease inhibition inferred.

At equal type II and MMP13 inputs, type III can compete both for
biglycan and for the protease. Count one trimer per contact, and
sum free biglycan and complexes with II, III and VI. Use one
representative site on each partner and 3/T allocation across routes.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_adamts2 import third
from runs.contributions.l02_bgn import ProteoglycanRetention, bgn
from runs.contributions.l02_col2a1 import fibril
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BiglycanAccess(Component):
    source = __doc__
    core: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(core, capacity=limit * core, grant=proportional)


class FibrillarBiglycan(ProteoglycanRetention):
    source = "R-HSA-2466238. Assume equal 1/(U T) capture and 4 T residence as for VI."


ii = cell.stock(cytosol, "matrix_biglycan_collagen_ii", U)
iii = cell.stock(cytosol, "matrix_biglycan_collagen_iii", U)
parts: tuple[Component, ...] = (
    BiglycanAccess(core=bgn),
    FibrillarBiglycan(core=bgn, partner=fibril, bound=ii).named("biglycan_ii"),
    FibrillarBiglycan(core=bgn, partner=third, bound=iii).named("biglycan_iii"),
)
start: dict[Stock, Quantity] = {ii: 0 * U, iii: 0 * U}
