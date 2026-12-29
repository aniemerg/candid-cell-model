"""R-HSA-2395223. Select the two-HLKNL route to hydroxylysyl
pyridinoline for compatible type I sites (calf aorta, PMID 3595596).
One link retains two telopeptide-derived residues and one helical Hyl.
The second helical residue stays on collagen. Assume it becomes
available again to the shared divalent cross-link reactions.

Lump dehydration and oxidation with buffered small molecules.
Choose 0.05/(U T) including pair symmetry, giving 0.1/T fractional
loss at 1 U HLKNL, slower than the initial Amadori step. No direct
rate conversion from animal tissue to this illustrative human cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_hlknl import stable
from runs.contributions.l02_hydroxyallysine import helix
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxylysylPyridinoline(Component):
    source = __doc__
    divalent: Stock = reads_amount(U)
    trivalent: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    alignment = parameter(0.05 / (U * T), nonnegative=True)
    mature = cycle(rate=alignment * divalent * divalent,
                   per_cycle=[spend(2, divalent), form(1, trivalent), form(1, freed)],
                   publish_extent=True)


mature = cell.stock(cytosol, "extracellular_collagen_i_hl_pyr", U)
route = HydroxylysylPyridinoline(divalent=stable, trivalent=mature, freed=helix)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {mature: 0 * U}
