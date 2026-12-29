"""Q9BRY0 RHEA:29351. Optional mammary epithelial zinc recovery.
PMID 19458277 supports mouse ZIP3 luminal localization and reuptake.
PMID 15054103 supports zinc-dependent withdrawal and constitutive
cycling in transfected cells. Transfer both to human as hypotheses.
Use the single external zinc pool as apical, omitting basolateral
ZIP5. No inference about milk composition or secretion.

Compare initially internal versus exposed ZIP3 at equal total protein.
Follow bath zinc and lysosomal capture. Count both carrier states
plus retirement. Each inward transfer removes one bath zinc and
adds one mobile zinc, including subsequent binding and storage in
the balance.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_zip4 import ZincEntry, mobile, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


surface = cell.stock(cytosol, "apical_zip3", U)
internal = cell.stock(cytosol, "internalized_zip3", U)
# Match ZIP4 uptake and cycling, including protected internal protein
# and 2/T surface access. The 0.25 U midpoint is illustrative.
route = ZincEntry(bath=outside, available=mobile, surface=surface, internal=internal).named("zip3_reuptake")
parts: tuple[Component, ...] = (
    route, Access(pool=surface).named("zip3_surface_access"),
    synthesis(surface, 0 * U / T, source="Optional pulse of mature apical sites."),
    degradation(surface, 0.1 / T, source="Borrow ZIP4 10 T exposed residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, internal: 0 * U}
