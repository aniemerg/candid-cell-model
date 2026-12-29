"""Reactome R-HSA-2213195, skin collagen assembly reviewed in
doi:10.1111/joa.12584. Lateral association follows antiparallel pairing.
Resolve a minimal patch of two mature dimers (12 COL7A1 chains), not
a fixed fibril length. Only unbound dimers enter, competing with NC1
capture by laminin and IV. Assume early patches exchange before stable
crosslinking. Borrow IV capture scale 1/(U T) with half for unordered
pairs and 0.1/T dissociation. Use existing extracellular proxy and share.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l02_col7a1 import mature


class LateralAssembly(Component):
    source = __doc__
    patch: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    pair = cycle(rate=encounter * mature * mature,
                 per_cycle=[spend(2, mature), form(1, patch)], publish_extent=True)
    split = cycle(rate=release * patch, per_cycle=[spend(1, patch), form(2, mature)])


patch = cell.stock(cytosol, "matrix_collagen_vii_lateral_pair", U)
reaction = LateralAssembly(
    patch=patch,
    mature=mature,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    patch: 0 * U,
}
