"""Q9UBY0 RHEA:29419. Optional epithelial NHE2.
PMID 10444453 supports human sodium-dependent recovery after
acidification. PMID 11698263 measured 3 h versus 24 h membrane
half-lives for NHE2 and NHE1 in PS120 and Caco-2 cells. Transfer
only the eightfold relative loss hazard, without converting h to T.
Lump retrieval and lysosomal destruction into retirement.

Compare Na/K pump demand after an identical internal proton pulse
with equal initial NHE2 and NHE1 in separate orientations of the
shared bath. Use apical bath for NHE2. Count mature sites and
retirement. Each net Na entry returns one H to bath. Sum each ion
over both pools without interpreting proton equivalents as pH.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_nhe1 import SurfaceExchange, sodium_in, sodium_out, h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "apical_nhe2_sites", U)
# Match NHE1 per-site kinetics and assume permissive regulatory partners.
route = SurfaceExchange(carrier=active, ni=sodium_in, no=sodium_out, hi=h_in, ho=h_out).named("nhe2")
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional apical delivery in active site equivalents."),
    degradation(active, 0.8 / T, source="PMID 11698263 relative loss, 8 times NHE1 0.1/T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
