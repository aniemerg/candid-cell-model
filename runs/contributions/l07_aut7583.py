"""CPX-7583 conditional p300 recruitment.

CPX-914 distinguishes this cohort from CPX-7581. PMC4323097 Fig 1
shows PCGF5 bridging AUTS2 to RING1B in vitro. Extrapolate bridging
to RING1A without assigning paralog-specific preferences. With 0.5 U
of PCGF5 sets, RYBP and CKIIA2, add 0.5 U of CKIIA1 to divert RYBP
and assembled cores from CPX-7581.

The packet's inferred activating state lacks H2A ligase activity. Use
one functional set per (0) partner with the existing assembly, p300
capture and H3K27ac rates. Keep CK2-associated sets stable over 4 T.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_pcgf5 import core
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_ck2a1 import ck2a1
from runs.contributions.l07_yaf2 import activating_variant
from runs.nuclear_inventory import cell, nucleus

assembled = cell.stock(nucleus, "prc1_7583_assembled", U)
bound = cell.stock(nucleus, "prc1_7583_p300", U)
start: dict[Stock, Quantity] = {assembled: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = activating_variant(
    "7583", core, rybp, ck2a1, assembled, bound,
)
