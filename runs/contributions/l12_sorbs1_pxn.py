"""Compare vinculin return and CBL capture with varying occupied
paxillin contacts in a coexpression pulse. Each stabilized bridge
retains one SORBS1, paxillin, vinculin and filament ACTB unit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_pxn_vcl import tether
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_sorbs1 import cap
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CapRetention(SkaPairing):
    source = (
        "PMID 17082770, CAP binds paxillin, requires vinculin for "
        "adhesion localization and suppresses adhesion turnover. "
        "Assume accessible proline-rich PXN on existing LD2:VCL "
        "actin tethers and CAP departure before tether loss. Exclude "
        "CBL recruitment by this localized fraction on spatial grounds. "
        "Borrow 1/(U T) encounter and 2 T dwell from actin tethering."
    )


held = cell.stock(cytosol, "sorbs1_pxn_vcl_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=cap).named("sorbs1_partition_access"),
    Access(pool=tether).named("pxn_vcl_actb_access"),
    CapRetention(first=tether, second=cap, pair=held).named("sorbs1_pxn_capretention"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
