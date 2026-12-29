"""USH1C PDZ1 occupancy during hair-cell USH2 assembly.

PMIDs 16301216 and 16301217 support binding to terminal motifs
of long membrane usherin and VLGR1, including cytodomain binding
in the murine inner-ear study. Test an accessible pretransport
cohort in developing hair cells. Assume one occupied terminal
motif excludes WHRN or PDZD7 on that chain until dissociation.
Colocalization at synapses does not establish this competition
at ankle links. Keep intestinal harmonin and short soluble
usherin out of this pulse.

Vary local harmonin at equal membrane cargo and compare MYO7A
capture and delivery in l12_ush2. Count one harmonin and one
membrane chain in each alternate contact, neither in motor use.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_ush2 import Access, AnkleContact, adgrv1, usherin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HairCellHarmonin(AnkleContact):
    source = "Assume matching USH2 capture and 2 T release for either tail to isolate occupancy."


free, left, right = states = tuple(cell.stock(cytosol, name, U) for name in (
    "hair_cell_ush1c", "membrane_ush2a_ush1c", "membrane_adgrv1_ush1c",
))
parts: tuple[Component, ...] = (
    HairCellHarmonin(scaffold=free, partner=usherin, assembled=left).named("ush1c_usherin"),
    HairCellHarmonin(scaffold=free, partner=adgrv1, assembled=right).named("ush1c_vlgr1"),
    *(Access(pool=s).named("hair_cell_access_" + name) for s, name in (
        (free, "harmonin"), (usherin, "usherin"), (adgrv1, "vlgr1"),
    )),
    synthesis(free, 0 * U/T, source="Optional local supply of PDZ1-accessible harmonin."),
    degradation(free, 0.05/T, source="Assume free lifetime ten times terminal contact duration."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
