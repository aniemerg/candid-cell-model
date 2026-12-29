"""Human-GEM 2.2.0 MAR04788, RHEA:24249 and PMC4254113 Fig 1.
Select mitochondrial Q9BYV1, excluding human peroxisomal AGXT.
Resolve a forward pulse of the PLP/PMP half reactions. The existing
R-BAIBA pathway reads available PLP sites. Ignore cross-pairing of
acceptors and reverse turnover in this comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_niaufx import ala
from runs.contributions.l03_aadat import glycine
from runs.contributions.l03_agxt2 import active
from runs.contributions.l03_hoga1 import glyoxylate
from runs.contributions.l03_pdk4 import substrate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixAlanineDonation(Component):
    source = (
        "Two equal half steps at 0.6/T at unit substrate match "
        "the 0.3/T nominal R-BAIBA cycle scale. Assume bound PMP "
        "protected. Each site holds one amino group until transfer."
    )
    plp: Stock = reads_amount(U)
    pmp: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    glyoxylate: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    k = parameter(0.6 / (U * T), nonnegative=True)
    accept = cycle(rate=k * plp * alanine,
                   per_cycle=[move(1, plp, pmp), move(1, alanine, pyruvate)], publish_extent=True)
    donate = cycle(rate=k * pmp * glyoxylate,
                   per_cycle=[move(1, pmp, plp), move(1, glyoxylate, glycine)], publish_extent=True)


pmp = cell.stock(matrix, "agxt2_pmp", U)
parts: tuple[Component, ...] = (
    MatrixAlanineDonation(plp=active, pmp=pmp, alanine=ala, pyruvate=substrate,
                          glyoxylate=glyoxylate, glycine=glycine),
    Access(pool=active).named("agxt2_plp_access"),
    Access(pool=glyoxylate).named("matrix_glyoxylate_access"),
)
# Keep AGXT2 replacement in l03_agxt2. Vary HOGA1 at fixed
# alanine supply. GLDC gains one glycine per donation. Excess
# pyruvate extent over glycine extent counts retained amino groups.
start: dict[Stock, Quantity] = {pmp: 0 * U}
