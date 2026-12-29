"""Human UBC post-translational route. R-HSA-8853515, PMID 26235645
(precursor processing in HeLa extracts), P0CG48. One terminal valine
and nine ubiquitin units per optional intact precursor. Represent one
UCHL3-first route. Retain the intervening linear chains so their
cleavage competes with continued fragmentation before E1 loading.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dus2 import valine
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ubb import di, otulin, tri, usp5
from runs.contributions.l09_uchl3 import Deconjugation, active, ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChainCut(Deconjugation):
    source = (
        "PMID 26235645. USP5 trims one unit from the proximal end. "
        "Choose a representative internal OTULIN cut giving two "
        "unequal fragments, without assigning measured site bias. "
        "Borrow UBB scale 1/(U T) per chain per enzyme, water buffered."
    )


precursor = cell.stock(cytosol, "intact_ubc", U)
long = {n: cell.stock(cytosol, f"free_linear_ub_{n}", U) for n in range(4, 10)}
chains = {1: ubiquitin, 2: di, 3: tri, **long}
parts: tuple[Component, ...] = (
    Deconjugation(enzyme=active, adduct=precursor, peptide=valine,
                  free=long[9]).named("trim_ubc_extension"),
    *(ChainCut(enzyme=enzyme, adduct=chain, peptide=chains[k],
               free=chains[n - k]).named(f"{label}_linear_ub_{n}")
      for n, chain in long.items()
      for label, enzyme, k in (("usp5", usp5, 1), ("otulin", otulin, (n - 1) // 2))),
    *(Access(pool=chain).named(f"linear_ub_{n}_access") for n, chain in long.items()),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, **dict.fromkeys(long.values(), 0 * U)}
