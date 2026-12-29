"""DAAM2-dependent partition of gelsolin between caps and disposal.

PMID 24223803 links DAAM2 to actin regulation. PMC8896627 Fig 6
reports faster gelsolin degradation over 8 h in primary mouse
oligodendrocytes and increased ubiquitination in Oli-Neu cells.
Test the proposed NEDD4 recruitment mechanism in a conditional
human glial pulse. Assume a compatible subset of sorting-competent
NEDD4 and restriction to uncapped cytosolic gelsolin. No hours/T map.

Compare end growth and LAPTM5 entry across DAAM2 at fixed NEDD4.
Each docking unit holds one adaptor and one active enzyme. Include
tagged, busy and processed in gelsolin totals with the existing cap.
One donor package per commitment. Proteasome occupancy returns on exit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_gsn import gsn
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_laptm5 import nedd4
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DaamRecruitment(TransContact):
    source = (
        "Assume effective 1/(U T) binding and 2 T residence. Borrow "
        "SPOP tagging at unit active complex and donor, including "
        "implicit HECT transfer. Bound NEDD4 escapes free turnover."
    )


adaptor, active, tagged, busy, products = states = tuple(cell.stock(cytosol, label, U) for label in (
    "available_daam2", "daam2_nedd4", "tagged_gsn", "proteasome_gsn", "gsn_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    DaamRecruitment(receptor=adaptor, sites=nedd4, occupied=active).named("daam2_gsn_daamrecruitment"),
    Access(pool=gsn).named("cytosolic_gelsolin_access"),
    Tagging(ligase=active, donor=donor, client=gsn, tagged=tagged).named("tag_gsn"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_gsn"),
    Process(bound=busy, free=free, products=products).named("process_gsn"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
