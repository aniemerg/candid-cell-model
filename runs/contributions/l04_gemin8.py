"""PMIDs 16434402 and 17023415. Human Gemin8 supports recruitment
of the Gemin6/7 module for productive Sm association. Resolve one
bridge on a supplied SMN:Gemin2 slot lacking that module. This pool
precedes l04_gemin6 and excludes l04_gemin2 cores lacking Gemin2.
Binding order is illustrative. Compare delivered U1 at matched core
and dimer with limiting Gemin8. Account for free, precursor-bound and
incorporated Gemin8 through cumulative Gemin6/7 recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_gemin6 import Access, CapPartner, precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GeminBridge(CapPartner):
    source = "Borrow Gemin6/7 encounter at 4/(U T) and 2 T reversible residence."


core = cell.stock(cytosol, "smn_gemin2_without_gemin678", U)
bridge = cell.stock(cytosol, "free_gemin8", U)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("gemin8_precursor_access"),
    GeminBridge(cap=core, partner=bridge, occupied=precursor, association=4 / (U * T)),
)
start: dict[Stock, Quantity] = {core: 0 * U, bridge: 0 * U}
