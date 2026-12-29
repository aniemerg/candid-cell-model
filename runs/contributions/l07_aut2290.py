"""CPX-2290 conditional p300 recruitment.

R03 roster CPX-914 and Q8IY57. Mouse ESC RING1B pull-down data
(doi:10.1038/s41467-023-42507-9) motivate competition for a Ring core.
Transfer that assumption to RING1A. With 0.5 U each of RING1-PCGF3
cores, RYBP and CKIIA1, add 0.5 U YAF2. Quantify displacement of
CPX-2286 using assembly extents and free plus occupied sets.

The packet's inferred activating state lacks H2A ligase activity. Use
one functional set per (0) partner with the existing assembly, p300
capture and H3K27ac rates. Keep CK2-associated sets stable over 4 T.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_yaf2 import core
from runs.contributions.l07_yaf2 import yaf2
from runs.contributions.l07_ck2a1 import ck2a1
from runs.contributions.l07_yaf2 import activating_variant
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "prc1_2290_assembled", U)
bound = cell.stock(nucleus, "prc1_2290_p300", U)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = activating_variant(
    "2290", core, yaf2, ck2a1, assembled, bound,
)
