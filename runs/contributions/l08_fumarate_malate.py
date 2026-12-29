"""Human-GEM 2.2.0 MAR04855, Q02978. Biochem Soc Trans 52:529
(2024), ref 54 discussion, supports slow mitochondrial fumarate entry.
Treat attribution to SLC25A11 as conditional. Follow dianion exchange
and matrix FH P07954 hydration. Keep matrix and cytosolic FH distinct.
Assume rapid outer membrane exchange and buffered water.

Compare MDH2 use after a cytosolic fumarate pulse with and without
matrix FH. Each imported fumarate exports one malate. Matrix hydration
can replace that malate. Count C4 units across both acids and sides.
Preserve l03_slc25a11 turnover and its local 10 min/T mapping.
Niu PMID 35579278 EV2 Tab3 row 5151 total 3.23 million copies/cell
does not resolve ploidy, inserted fraction or copies/U.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_slc25a11 import active, malate_c, malate_m
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fh import FumarateHydration, fumarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FumarateMalate(Component):
    source = (
        "Use the SLC25A11 symmetric 1 U scales with 1% of the "
        "oxoglutarate turnover as a slow tracer approximation. "
        "Neglect displacement of the main substrate in this limit. "
        "Assume equal volumes and 2/T shared matrix fumarate access."
    )
    carrier: Stock = reads_amount(U)
    fc: Stock = reads_amount(U)
    fm: Stock = reads_amount(U)
    mc: Stock = reads_amount(U)
    mm: Stock = reads_amount(U)
    turnover = parameter(0.01 / T, nonnegative=True)
    _rate = turnover * carrier / (1 * U + mc + fc) / (1 * U + mm + fm)
    entry = cycle(rate=_rate * fc * mm,
                  per_cycle=[move(1, fc, fm), move(1, mm, mc)], publish_extent=True)
    return_flux = cycle(rate=_rate * fm * mc,
                        per_cycle=[move(1, fm, fc), move(1, mc, mm)], publish_extent=True)


fumarate_m = cell.stock(matrix, "fumarate", U)
fh = cell.stock(matrix, "matrix_fh_sites", U)
exchange = FumarateMalate(carrier=active, fc=fumarate, fm=fumarate_m, mc=malate_c, mm=malate_m)
# Transfer the cytosolic FH 4.4 equilibrium approximation to matrix sites.
parts: tuple[Component, ...] = (
    exchange, Access(pool=fumarate_m).named("matrix_fumarate_access"),
    FumarateHydration(enzyme=fh, acid=fumarate_m, hydrated=malate_m).named("matrix_fh_hydration"),
    synthesis(fh, 0 * U / T, source="Optional mature tetramer site equivalents."),
    degradation(fh, 0.1 / T, source="Borrow cytosolic FH 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {fumarate_m: 0 * U, fh: 0 * U}
