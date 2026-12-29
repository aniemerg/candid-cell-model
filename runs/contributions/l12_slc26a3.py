"""P40879 GO:0140900. Compare CAD flux with opposite bicarbonate partitions.

PMC3043631 measured native and recombinant DRA exchange, finding
evidence against 2 chloride per bicarbonate. Choose the electroneutral
1:1 model for this optional epithelial surface. Treat the chloride bath
as apical. Do not infer pH from bicarbonate alone. Count total bath plus
cytosolic bicarbonate with hydration and CAD extents, and count chloride
on both sides. Both internal substrates reuse existing allocations.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChlorideExchange(Component):
    source = (
        "Assume symmetric binding, one alternating site and equal reference "
        "volumes. Use reversible saturating two-substrate exchange with "
        "a shared denominator for competing orientations. Match the 1 U "
        "half scale and 1/T turnover of the SLC6A14 illustration. Net "
        "flux vanishes at equal chloride to bicarbonate ratios."
    )
    carrier: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _scale = turnover * carrier / ((half + ci + bi) * (half + co + bo))
    absorb = cycle(rate=_scale * co * bi, per_cycle=[move(1, co, ci), move(1, bi, bo)],
                   publish_extent=True)
    secrete = cycle(rate=_scale * ci * bo, per_cycle=[move(1, ci, co), move(1, bo, bi)],
                    publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc26a3", U)
outside = cell.stock(cytosol, "bicarbonate_outside", U)
exchange = ChlorideExchange(carrier=carrier, ci=chloride_in, co=chloride_out, bi=bicarbonate, bo=outside)
parts: tuple[Component, ...] = (
    exchange,
    synthesis(carrier, 0 * U / T, source="Optional surface pulse, no replenishment assumed."),
    degradation(carrier, 0.1 / T, source="Borrow SLC6A14 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, outside: 0 * U}
