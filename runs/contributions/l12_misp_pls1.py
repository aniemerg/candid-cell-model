"""PMID 35443169 and PMC10033394: MISP-bundled filaments recruit
PLS1 in epithelial cells. Compare filament available to ezrin and
motor recruitment with varying fimbrin. Count two ACTB, one MISP
and one PLS1 equivalent per reinforced bridge. Fimbrin joins the
existing filament pair without consuming additional ACTB.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_misp import bridge
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FimbrinRetention(SkaPairing):
    source = (
        "Test cooperative stabilization by requiring PLS1 departure "
        "before MISP bridge opening. Use the brush-border context "
        "only. Borrow MISP 1/(U T) encounter and 2 T residence with "
        "an initial pulse of binding-competent fimbrin. No direct "
        "MISP-PLS1 protein contact required."
    )


free = cell.stock(cytosol, "rootlet_available_pls1", U)
held = cell.stock(cytosol, "misp_actb_bridge_pls1", U)
parts: tuple[Component, ...] = (
    Access(pool=bridge).named("misp_bridge_access"),
    FimbrinRetention(first=bridge, second=free, pair=held),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
