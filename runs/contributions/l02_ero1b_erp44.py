"""PMID 11847130 reports mixed disulfides between ERp44 and
both human ERO1 isoforms. Use the accessible luminal ERO1B
cohort. Interpret increased association as occupancy only. Assume
internal ERO1B disulfide exchange followed by reversal, leaving
one bond redistributed and requiring no net oxygen, GSH or ATP.
Do not assign a regulatory cysteine or infer catalytic activation.

At fixed IP3 and LMAN1 vary ERO1B and compare ITPR1 inhibition
and ERp44 export. Select a short-lived pre-export contact which
withholds both participants from other functions. Count one FAD
and one ERO1B in the mixed state along with one ERp44.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_ero1b import active
from runs.contributions.l02_erp44 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EroRetention(SkaPairing):
    source = "Assume unit capture and 2 T reversal like the ITPR1 occupancy comparison."


mixed = cell.stock(cytosol, "er_mixed_ero1b_erp44", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("luminal_ero1b_access"),
    EroRetention(first=active, second=free, pair=mixed),
)
start: dict[Stock, Quantity] = {mixed: 0 * U}
