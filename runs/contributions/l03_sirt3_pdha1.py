"""OmniPath Q9NTG7 to P08559, PMID 25152236. Human cell
and acetylation-mimic results support direct SIRT3 action at
PDHA1 K321 and higher PDH activity after deacetylation. Transfer
the direction only. Model an optional pre-acetylated fraction
of otherwise competent unphosphorylated PDC sites. Use complete
suppression of those sites as an upper contrast, not a measured
effect. Exclude combined phosphorylation and acetylation here.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_pdk4 import pdc
from runs.contributions.l03_sirt3 import sirt, nad, nam, acetyl_adpr
from runs.contributions.l03_sirt3_sod2 import SiteDeacetylation
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


modified = cell.stock(matrix, "pdc_pdha1_k321ac", U)
parts: tuple[Component, ...] = (
    SiteDeacetylation(enzyme=sirt, modified=modified, product=pdc, donor=nad,
                      nicotinamide=nam, released=acetyl_adpr).named("sirt3_pdha1"),
)
# Reassign part of resting PDC to modified at fixed total sites.
# One NAD spent per site restored to PDK4 or pyruvate capture.
# The acetyl group goes to ADP-ribose.
start: dict[Stock, Quantity] = {modified: 0 * U}
