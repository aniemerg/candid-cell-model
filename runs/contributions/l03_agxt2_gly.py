"""Human-GEM 2.2.0 MAR04788, RHEA:24249 and PMC4254113 Fig 1.
Select mitochondrial Q9BYV1, excluding human peroxisomal AGXT.
Resolve a forward pulse of the PLP/PMP half reactions. The existing
R-BAIBA pathway reads available PLP sites. MAR03793 RHEA:18396 PMID 5773299 supports
return to R-BAIBA from alanine and methylmalonate semialdehyde.
Assume rapid stereochemical equilibration in the pooled aldehyde
of l03_aldh6a1. Exclude reverse glycine transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_niaufx import ala
from runs.contributions.l03_aadat import glycine
from runs.contributions.l03_agxt2 import active, baiba, aldehyde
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
    semialdehyde: Stock = reads_amount(U)
    baiba: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    k = parameter(0.6 / (U * T), nonnegative=True)
    accept = cycle(rate=k * plp * alanine,
                   per_cycle=[move(1, plp, pmp), move(1, alanine, pyruvate)], publish_extent=True)
    # Equal acceptance coefficients are a null comparison.
    # l03_agxt2 already implements net BAIBA + pyruvate reversal.
    regenerate = cycle(rate=k * pmp * semialdehyde,
                       per_cycle=[move(1, pmp, plp), move(1, semialdehyde, baiba)],
                       publish_extent=True)
    donate = cycle(rate=k * pmp * glyoxylate,
                   per_cycle=[move(1, pmp, plp), move(1, glyoxylate, glycine)], publish_extent=True)


pmp = cell.stock(matrix, "agxt2_pmp", U)
parts: tuple[Component, ...] = (
    MatrixAlanineDonation(plp=active, pmp=pmp, alanine=ala, pyruvate=substrate,
                          glyoxylate=glyoxylate, glycine=glycine, semialdehyde=aldehyde, baiba=baiba),
    Access(pool=pmp).named("agxt2_pmp_access"),
    Access(pool=aldehyde).named("methylmalonate_semialdehyde_access"),
    Access(pool=active).named("agxt2_plp_access"),
    Access(pool=glyoxylate).named("matrix_glyoxylate_access"),
)
# Keep AGXT2 replacement in l03_agxt2. Vary HOGA1 at fixed
# alanine supply. GLDC gains one glycine per donation. Excess
# pyruvate extent over both donation extents counts retained amino
# groups. BAIBA regeneration competes with ALDH6A1 for C4.
start: dict[Stock, Quantity] = {pmp: 0 * U}
