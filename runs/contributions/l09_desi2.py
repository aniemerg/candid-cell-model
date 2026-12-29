"""Q9BSY9 RHEA:19233. PMID 35427157 supports thioesterase
activity on synthetic probes including DPP-5. Treat the accessible
site pulse in l09_desi1 as an overlapping reporter cohort. Extension
to exposed protein thioesters is conditional. No native substrate
identity or relative enzyme efficiency assigned.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_desi1 as d
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "active_desi2", U)
# Match DESI1 low-load kinetics to isolate the effect of adding
# active sites. Product now counts both routes. Their extents
# resolve each contribution to palmitate available for FABP1.
route = d.CytosolicDepalmitoylation(enzyme=active, acylated=d.substrate,
                                    thiol=d.product, acid=d.palmitate).named("desi2_release")
parts: tuple[Component, ...] = (
    route, Access(pool=d.substrate).named("desi_shared_site_access"),
    synthesis(active, 0 * U / T, source="Optional coincident cytosolic pulse."),
    degradation(active, 0.1 / T, source="Borrow DESI1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
