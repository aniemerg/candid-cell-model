"""CPX-2286 conditional p300 recruitment.

R03 CPX-914 distinguishes this partner set from the mixed CK2 pulse.
PMC4323097 Fig 1a associates AUTS2 with PCGF3 and RING proteins.
Extrapolate activating behavior from the related PCGF5 preparation.
At 0.5 U each RYBP and CKIIA1, supply 0.5 U available PCGF3-RING1
cores alongside PCGF5 cores. Compare CPX-7583 occupancy and total
H3K27 writing. Preformed CPX-2285 is a separate committed input.

The packet's inferred activating state lacks H2A ligase activity. Use
one functional set per (0) partner with the existing assembly, p300
capture and H3K27ac rates. Keep CK2-associated sets stable over 4 T.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_yaf2 import core
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_ck2a1 import ck2a1
from runs.contributions.l07_yaf2 import activating_variant
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "prc1_2286_assembled", U)
bound = cell.stock(nucleus, "prc1_2286_p300", U)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = activating_variant(
    "2286", core, rybp, ck2a1, assembled, bound,
)
