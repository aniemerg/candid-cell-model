"""R-HSA-4085133. PMID 20705068 solid-phase assays support
direct lumican core binding independent of cations and glycans.
Use available matrix lumican and assume temporary exclusion from
collagen I. Isolated I-domain Kd >= 200 nM does not calibrate U.
Borrow 1 T unit encounter and 2 T dwell from collagen retention.
Vary receptor supply and compare fibromodulin-directed oxidation.
Each occupied site holds one lumican, integrin and talin."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_lum import lum
from runs.contributions.l02_integrin_ii import alpha2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LumicanIntegrin(MatrixContact):
    source = __doc__


held = cell.stock(cytosol, "lumican_itga2_itgb1_talin", U)
parts: tuple[Component, ...] = (
    LumicanIntegrin(receptor=alpha2, matrix=lum, bound=held),
    Access(pool=lum).named("matrix_lumican_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
