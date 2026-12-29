"""Compare cortical GLUT4 capture and ciliary cargo loading in a
PDE6D-expressing cell. Include both soluble complexes in carrier and
Rab13 counts with the original bound nucleotide. Soluble Rab13 cannot
reach cortical DENND2B or MICAL-L2 until it returns to the membrane.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_pde6d import carrier
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab13 import active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabExtraction(SkaPairing):
    source = (
        "O43924 PMID 9712853 human delta-PDE and membrane-associated "
        "Rab13. Assume one carrier shields one prenylated Rab13 and "
        "can release it back into the same cortical pool. Borrow "
        "PDE6D 1/(U T) capture and assume 2 T soluble residence with "
        "no nucleotide preference or exchange in transit. Restrict "
        "extraction to unoccupied switches."
    )


soluble_gdp = cell.stock(cytosol, "pde6d_rab13_gdp", U)
soluble_gtp = cell.stock(cytosol, "pde6d_rab13_gtp", U)
parts: tuple[Component, ...] = (
    Access(pool=inactive).named("rab13_exchange_or_extraction"),
    RabExtraction(first=carrier, second=inactive, pair=soluble_gdp).named("rab13_gdp_extraction"),
    RabExtraction(first=carrier, second=active, pair=soluble_gtp).named("rab13_gtp_extraction"),
)
start: dict[Stock, Quantity] = {soluble_gdp: 0 * U, soluble_gtp: 0 * U}
