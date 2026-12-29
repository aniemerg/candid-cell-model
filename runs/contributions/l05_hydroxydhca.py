"""Human-GEM MAR01756, MAR01759 and MAM00037x (MAR01761 product).
Use only the 24R,25R subset of incoming free 3alpha,7alpha,24-triol acid.
This input requires no C25 inversion. Preserve the absence of 12alpha OH
through shortening into chenodeoxycholoyl-CoA. Compare the two BAAT
branches during simultaneous inputs at limiting CoA.

PMID 25168382 supports ABCD3 dependence for C27 processing. Extend
l08_dhca activation and net delivery to the hydrated side chain at equal
dilute rates and effective ATP cost. No measured substrate preference.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_thca_entry as entry
from runs.contributions.l08_dhca import hydroxy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


acid = cell.stock(cytosol, "hydroxy_dhca_24r_25r", U)
ester = cell.stock(cytosol, "hydroxy_dhca_24r_25r_coa", U)
parts: tuple[Component, ...] = (
    entry.SterolLigation(
        ligase=entry.ligase, bile=acid, carrier=entry.free_coa, ester=ester,
        donor=entry.atp_c, spent=entry.amp, phosphate=entry.ppi,
    ).named("hydroxy_dhca_ligation"),
    entry.EsterDelivery(
        transporter=entry.abcd3, outer=ester, inner=hydroxy,
        donor=entry.atp_c, spent=entry.adp_c, pi=entry.phosphate_c,
    ).named("hydroxy_dhca_delivery"),
)
start: dict[Stock, Quantity] = {acid: 0 * U, ester: 0 * U}
