"""Q495M9. Can SANS affect both harmonin and motor availability?

PMID 20142502 supports stable harmonin PDZ1 supramodule contact
with SANS. doi:10.1038/ncomms15864 Table 4 reports Kd 130 nM for
SANS CEN-PBM with MYO7A MF1. Assume one motor unit joins one
preformed pair in a developing hair-cell patch. Treat this as an
anchoring-competent reservoir, without directed travel. PDZ1 use
precludes simultaneous usherin tail capture. Exclude retinal,
intestinal and nuclear pools.

Titrate local SANS at matched MYO7A and WHRN. Compare free
membrane usherin, PDZD7 pairing and l12_ush2 motor transit.
Pair and ternary retain one SANS and one harmonin. Only ternary
also retains motor. No anchor force or actin steps inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_ankle_harmonin import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_myo7a import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HairAdaptor(SkaPairing):
    source = (
        "Assume 1 µM/U locally and unit association. Transfer fragment "
        "Kd as 0.13/T motor escape. Assume slower 0.05/T dissociation "
        "of the free adaptor pair as a stable-contact scenario."
    )


sans, pair, ternary = states = tuple(cell.stock(cytosol, label, U) for label in (
    "hair_cell_ush1g", "hair_cell_ush1g_ush1c", "hair_cell_ush1g_ush1c_myo7a",
))
parts: tuple[Component, ...] = (
    HairAdaptor(first=sans, second=free, pair=pair, off=0.05/T).named("sans_harmonin"),
    HairAdaptor(first=pair, second=motor, pair=ternary, off=0.13/T).named("sans_motor"),
    Access(pool=sans).named("hair_sans_access"),
    Access(pool=pair).named("hair_sans_harmonin_access"),
    synthesis(sans, 0 * U/T, source="Optional local SANS supply."),
    degradation(sans, 0.05/T, source="Borrow free MYO7A lifetime for available SANS."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
