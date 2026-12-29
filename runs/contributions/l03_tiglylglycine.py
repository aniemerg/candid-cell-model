"""Human-GEM MAR11509. Use the same conditional GLYAT sites
for two consecutive isoleucine-derived donors. Borrow reversible
isovaleryl coefficients for tiglyl-CoA without a measured ratio.
Keep saturated methylbutyrylglycine and unsaturated tiglylglycine
distinct. Assume dilute load across all GLYAT substrates.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_glyat import GlycineConjugation, active, coa, glycine
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_acadsb import tiglyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


conjugate = cell.stock(matrix, "tiglylglycine", U)
parts: tuple[Component, ...] = (
    GlycineConjugation(enzyme=active, ester=tiglyl, amino=glycine, conjugate=conjugate,
                       free=coa).named("glyat_tiglyl"),
    Access(pool=tiglyl).named("matrix_tiglyl_access"),
)
# This diversion restores one CoA after the two ETF reductions.
# Count tiglylglycine with tiglyl-CoA and hydrated product when
# comparing ACADSB output. Reverse transfer returns ECHS1 substrate.
start: dict[Stock, Quantity] = {conjugate: 0 * U}
