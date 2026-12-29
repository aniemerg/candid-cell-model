"""Human-GEM MAR03782. Select GLYAT Q6IB77 for the glycine
branch with isoleucine-derived 2-methylbutyryl-CoA. Keep
GLYATL1 on the separate glutamine route. Inherit reversible
isovaleryl coefficients for this C5 isomer as a sensitivity
assumption without inferring measured substrate preference.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_glyat import GlycineConjugation, active, coa, glycine
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_acadsb import precursor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


conjugate = cell.stock(matrix, "2_methylbutyrylglycine", U)
parts: tuple[Component, ...] = (
    GlycineConjugation(enzyme=active, ester=precursor, amino=glycine, conjugate=conjugate,
                       free=coa).named("glyat_methylbutyryl"),
    Access(pool=precursor).named("matrix_methylbutyryl_access"),
)
# At matched free CoA compare tiglyl formation from free and
# conjugated C5. Each reverse transfer restores one glycine and
# supplies one substrate capable of reducing two ETF equivalents.
start: dict[Stock, Quantity] = {conjugate: 0 * U}
