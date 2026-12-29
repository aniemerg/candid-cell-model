"""Human-GEM 2.2.0 MAR01754, MAM00615c and MAR01760 endpoint.
Resolve only incoming 24R,25R free acid from prior ester hydrolysis.
PMID 8069953 distinguishes multiple stereoisomers in rat liver preparations.
No inference of their distribution in humans. Already matching HSD17B4,
this fraction needs neither epimerization nor a second hydration.

Assume SLC27A5 and ABCD3 accept this hydroxylated C27 analogue,
borrowing dilute THCA activation and net delivery rates and coupling
from l06_thca_entry. Follow one ester CoA into peroxisomal oxidation
and C24 plus C3 cleavage. Compare BAAT supply at equal free CoA.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_thca_entry as entry
from runs.contributions.l05_thca import hydroxy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


acid = cell.stock(cytosol, "tetrahca_24r_25r", U)
ester = cell.stock(cytosol, "tetrahca_24r_25r_coa", U)
parts: tuple[Component, ...] = (
    entry.SterolLigation(
        ligase=entry.ligase, bile=acid, carrier=entry.free_coa, ester=ester,
        donor=entry.atp_c, spent=entry.amp, phosphate=entry.ppi,
    ).named("tetrahca_ligation"),
    entry.EsterDelivery(
        transporter=entry.abcd3, outer=ester, inner=hydroxy,
        donor=entry.atp_c, spent=entry.adp_c, pi=entry.phosphate_c,
    ).named("tetrahca_delivery"),
)
start: dict[Stock, Quantity] = {acid: 0 * U, ester: 0 * U}
