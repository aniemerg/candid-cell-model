"""R-HSA-9854463, PMID 28536275. Restore the existing matrix
IDH2 dimer after removing both K413 acetyl groups. Assume the
singly acetylated pair is still inactive, the second transfer
precedes reacetylation and reassociation is fast. Compare
NADPH supply after a matched acetylation pulse at varying
matrix SIRT3. Include the intermediate in dimer totals.

Borrow SOD2 site kinetics per encounter. Each completed reset
uses two NAD and releases two NAM and two acetyl-ADPR.
Buffered water. The intermediate retains one acetyl group.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_idh2_k413 as site, l03_sirt3 as s
from runs.contributions.l03_sirt3_sod2 import SiteDeacetylation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


single = cell.stock(matrix, "idh2_dimer_k413ac1", U)
parts: tuple[Component, ...] = (
    Access(pool=site.marked).named("idh2_double_access"),
    Access(pool=single).named("idh2_single_access"),
    *(SiteDeacetylation(enzyme=s.sirt, modified=x, product=y, donor=s.nad,
                        nicotinamide=s.nam, released=s.acetyl_adpr).named(f"sirt3_idh2_{i}")
      for i, (x, y) in enumerate(((site.marked, single), (single, site.target.active)))),
    degradation(single, site.target.loss, source="Match loss of both other IDH2 dimer states."),
)
start: dict[Stock, Quantity] = {single: 0 * U}
